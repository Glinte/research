# Compact interval returns through the seven-cell bulk

The subsequent [threshold-eighteen extension](seven-boundary-threshold.md)
also constructs first Sigma_18 returns. The threshold-64 constants below
describe the original construction and remain the API default.

Let Q(b,a,c)=(1,1,b,1,a,c,1), and define

    Sigma = {Q(b,a,c): b>=1 and min(b,a,c)<64}.

The positive first Sigma return from every source with exactly two
parameters at least 64 now has a compact interval construction at fixed
mass. Its endpoint is an interval isometry after choosing the target
chart, and its ordinary clock is a rational polynomial of degree at most
three. Exact terminal-one, head-one and Q return counts are also retained.
Construction and evaluation are polynomial in binary mass.

The construction combines the [956 face rules](seven-boundary-faces.md)
with the [bulk passage theorem](seven-boundary-bulk.md). It sums entire
bulk excursions before returning to Sigma. It does not enumerate their
Q visits or ordinary sweeps.

Code: [interval compiler](seven_boundary_section.py).

## 1. A fixed number of charts

Fix total mass M=b+a+c+4. A two-large source has one small coordinate
s in {0,...,63}, excluding b=0. List the two large coordinates in their
physical order. A chart writes them as

    120t+r,       M-4-s-r-120t,       0<=r<120,

with both expressions at least 64. This gives one inclusive integer
interval for t, or an empty chart. There are at most

    (63+64+64)*120 = 22920

charts, independent of mass. The modulus 120 is divisible by the face
moduli 4 and 12 and by all bulk drift sizes 8, 12 and 20.

All face guards become affine interval restrictions on t. Substituting
the chart into a face rule gives affine endpoint coordinates and exact
univariate polynomial weights. Each relevant source residue group has
at most four face rules. Their domains partition the entire chart.

## 2. Leaving the bulk returns to Sigma

If the first Q endpoint has a parameter below 64, it is already the
positive first Sigma return. Otherwise apply the bulk controller.

A first Q return from Sigma cannot enter a closed all-bulk Q cycle.
The local gate is a permutation at fixed pair mass: it fixes the zero
left coordinate and cyclically permutes the positive left occupancies.
Hence a sweep is a permutation on the finite fixed-mass state space,
and its positive first return to Q is a permutation of Q. A vertex in
a closed Q cycle cannot have an additional predecessor outside that
cycle. This excludes the closed-bulk alternative for an actual Sigma
source.

The b=0 Q states also form a closed component: their prefix (1,1,0)
alternates with (2,0,0), its last zero remains an independent separator,
and the four-coordinate suffix evolves independently. Thus a positive-b
Q source cannot first return to b=0. The computed face rules also have
endpoint b>=1 on every source box.

Consequently every compiled source first returns to Sigma. Its intervening
Q states are all in the bulk, so no Sigma visit is omitted. The first-Q
rules and bulk controllers already exclude hidden Q visits inside each
compressed head-one passage.

## 3. Exact affine summation of the bulk drift

A bulk controller has prefix guards x_i>=g_i, at most twelve Q returns,
and net map x -> x+Delta. On a drifting residue cycle, one coordinate
decreases by d in {8,12,20}, one increases by d, and the other is fixed.
The controller's three weight polynomials W satisfy

    W(x+Delta)=W(x).

On an interval satisfying every prefix guard, suppose the decreasing
coordinate is alpha*t+beta. Since alpha is a multiple of 120, the
maximal number of complete controllers is exactly the affine function

    r(t) = (alpha/d)t + 1 + floor((beta-g)/d).

The combined endpoint is x+r(t)Delta and the combined weight is r(t)W(x).
Both the floor and the full intermediate guard are therefore handled
symbolically. If the endpoint is still in the bulk, a bounded prefix
of the next controller gives the first exit. When the initial full guard
fails, the same bounded prefix check finds the exit directly.

In a zero-shift controller, the full-guard interval must be empty by
the predecessor argument above. The remaining intervals exit before
the bounded controller finishes. The implementation rejects a purported
closed component rather than silently dropping those inputs.

## 4. Interval maps and a uniform construction bound

Native endpoints permute input coordinates and add constants. Their
slopes in t are therefore 120, -120 and zero. A bulk drift transfers
one coordinate to another; because there is only one positive and one
negative source slope, the same slope set is preserved after summation.
Their sum remains zero.

The first Sigma map is injective. Thus a whole nontrivial source
interval cannot collapse to a fixed endpoint. If a target coordinate
varies while remaining in {0,...,63}, its slope of magnitude 120 forces
that branch to be a singleton. On all other branches the small target
coordinate is constant, and the target chart parameter changes by
either +t or -t plus a constant. Splitting at the target thresholds
therefore gives genuine interval isometries, including singleton targets
with two small coordinates.

There is a direct bound independent of M. A bulk membership or full-guard
test produces at most three outside intervals and one continuing interval.
A bounded controller prefix produces at most 3L exit intervals, L<=12.
For one face rule, the initial outside pieces, failed full-guard prefixes,
and maximal-drift branch together produce at most

    3 + 9L + 3 + 3L <= 150

pieces. At most four face rules are applicable to a chart, so the raw
compiler produces at most 600 pieces per chart. Target-chart refinement
adds only a fixed number of affine threshold splits. These are uniform
bounds; the much smaller observed counts below are not used as a proof.

The initial clock degree is at most three. Bulk weights have degree at
most two and are multiplied by an affine repetition count, so the degree
remains at most three. The two section counts have degree at most two;
the number of Q returns is affine. All operations use exact rational
coefficients and integers with polynomially bounded bit lengths.

The fixed chart/rule bounds and bounded controller prefixes prove the
polynomial-binary-mass construction cost. There is no loop proportional
to a chart's number of states or to its compressed passage length.

## 5. Checks

Four tests pass, including independent ordinary first-Sigma passages,
binary chart endpoints, input rejection, and a separate closed-form
check of an unbounded bulk drift. The
[audit](results/seven-boundary-section.json) constructs every chart at
M=10000 and M=2^1000+7:

| Mass | Charts | Raw pieces | Maximum per chart |
| --- | ---: | ---: | ---: |
| 10000 | 22920 | 23386 | 2 |
| 2^1000+7 | 22920 | 23251 | 2 |

All source interval partitions and endpoint slopes pass. The audit makes
3214 differential comparisons with a separate numerical composition of
the proved Q returns and bulk passages; 2472 of those comparisons skip
multiple Q visits. Its largest Q return count has 998 bits, and its
largest clock has 2996 bits. These binary checks do not replay the huge
ordinary orbit.

Separately, 46 ordinary first-Sigma replays check 1815479 sweeps and
10892874 local gates. Twenty-one source hashes record the implementation.

For Q(66,9871,59), the first Sigma return is Q(66,61,9869), after
1962 Q returns and 333950058 ordinary sweeps. Its terminal-one count is
166770 and its head-one return count is 270756. The interval formula
also handles this family's arbitrary-size analogues.

## 6. The remaining counting construction

This native interval-return constructor now feeds the subsequent
[weighted component counter](seven-boundary-interval.md). It implements
the partial graph and stopped-orbit interface described below. Sources
with two small parameters, called corners here, still lack a complete
outgoing return construction.

A next executable target is to assemble the two-large chart maps with
corner targets as stopping vertices. They form an injective partial
permutation. For a queried source, cut its incoming edge, if present,
and use the existing polynomial-weight interval counter on its component.
Weights belong to source vertices, so this retains the final closing
return's clock in a cycle. A component containing a corner gives the
first corner passage; one containing none gives a complete primitive
period. Endpoint labels can be included as additional constant weights.
That interface and its construction cost are now verified in the follow-up.

It may be sufficient to construct only a forward-closed set of charts
containing the query, while allowing whole charts as an overapproximation;
the interval component calculation must then select the actual orbit.
Do not replace that component calculation by a sum over all chart states.

Completing corner returns would then close the section. An alternative is
a broader section that avoids forcing their long computations back to Q.
Neither the full seven-cell counter nor a growing-width exp(o(n)) bound
has been established.

```sh
python seven_boundary_section_audit.py
python -m unittest test_seven_boundary_section -q
```
