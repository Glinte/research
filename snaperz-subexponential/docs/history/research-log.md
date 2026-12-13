# Research log

> Historical record. For current conclusions and open problems, see
> [the counting results](../../counting-results.md). Run examples from
> [the project directory](../../README.md).

## Research notes

The [height-wave certificate](../../height-four-wave-cycle.md) supplies an
independent proof and full-phase implementation for an existing packet
cycle. The [one-sweep identification](../../wave-packet-identification.md)
corrects the initial claim of a new cycle family. The height word
`(322)^(k-1)32110`, k>=2, has primitive period `18k-9` and exact
arbitrary-time coordinates from eight repeated-block identities. Their
finite local certificates preserve all boundary interactions and prove
primitive-period minimality. A single height defect in an old wave
[first exits height three](../../height-three-delayed-exit.md) at time `6k-1`,
so the finite-horizon stabilization used at height two cannot extend
to height three. Six tests and an [audit](../../results/height-four-wave-cycle.json)
check 63 complete cycles, 3,104 phases and binary widths up to 3,324 bits.
The variable-height extension also reduces to the older packet counter.
These cycles are silent and noncanonical; no canonical counting gain
has been established.

The [orbit-relation theorem](../../orbit-relation-nonrational.md) separates
finite-state representation from arithmetic difficulty. On a regular
family of two silent waves, orbit membership is exactly
`gcd(9r+7,9s+7)=1`, with a modular-inverse first clock. A constructive
nonsemilinearity proof excludes a single uniform asynchronous finite-state
orbit recognizer, even with equal-width Catalan inputs and occupancy cap
four promised. It also prevents the direct finite-state-encoding use of
the bounded-automatic-action orbit theorem. Six tests and an
[audit](../../results/orbit-relation-nonrational.json) verify 130 complete cycles,
6,561 parsed queries and 10,003 arithmetic certificates. This is a
noncanonical family with easy arithmetic membership, not an exponential
size bound for width-dependent automata or a canonical counting result.

The [one-guard comb theorem](../../last-guard-combs.md) completes a positive
tree detour: for every n>=3, the modified sweep with only its final guard
has 2^(n-3) explicitly indexed cycles of primitive period 2n-1. Their
terminal histories, membership, phases and arbitrary-time queries admit
polynomial-time computation. The proof traces an arbitrary comb tree;
it does not extrapolate a fixed-width atlas. Six tests and an
[independent audit](../../results/last-guard-combs.json) check 1,023 complete
source cycles, all 6,917 Catalan states through width nine, and 1,001-bit
time queries through width 1,000. The original canonical orbit leaves
this family at width six, time six. This is a completed modified-model
result; further cycle catalogues need a specific canonical application.

The [guard-band detour](../../guard-band-map.md) interprets Snaperz cycles as
weighted boundaries obtained by attaching bands to ordinary-whirling
cycles. A constructive leaf-slide theorem proves that ordinary tree
rerooting plus just the final guard connects every Catalan state. Thus
explicitly closing the canonical root under these rotations and guard
repairs necessarily constructs the full Catalan space. There are exactly
`binom(2n-2,n-3)` bands, and the connected surface has genus asymptotic to
`n C_n/8`. This excludes a low-genus treatment of this specific complete
surface; it does not bound the canonical boundary's length or exclude
implicit algebra. Six focused tests and the
[audit](../../results/guard-band-map.json) verify 23,713 states and 2,058
constructive tree-control words. This is a completed structural detour,
not a new fixed-width counter or a subexponential algorithm.

The [critical-ring canonical embedding](../../critical-canonical-embedding.md)
identifies a concrete counting target inside the ring direction. The
two sources `(0,1,3,1,1,0)||1^n` and `(0,3,0,2,1,1,0)||1^n` have
initial height two and occupancies at most three. Their ring periods
are lcm(4,p_n) and lcm(11,p_n); their gcd recovers p_n, and the second
ring's actual last-coordinate parity recovers the midpoint bit.
The construction reuses the earlier stopped-sweep buffers. Its new
ring realization stays outside the entire noninvertible section.
Five new tests and 32 related tests pass; the
[audit](../../results/critical-canonical-embedding.json) includes 103755
all-input identities and fifty complete ring laps. This is a reduction,
not an accelerated solver, and the low height is an initial condition.

The [height-two ring theorem](../../height-two-rings.md) gives an exact
all-width critical-density class: if normalized parking height stays
at most two, the eventual primitive period is 1, 3 or 10. Eighteen
sweeps suffice to recognize the class or reject it, followed by exact
binary-time endpoint and occupancy-one queries. A finite graph proof
stabilizes at 74 vertices; six new tests and 43 related tests pass.
The [audit](../../results/height-two-rings.json) checks all 159570 height-two
inputs through width twelve and a 100065-cell, 3322-bit-time control.
Height three already permits the unbounded periods 3N-8 of our waves.
This is a sharp height threshold for rings, not a canonical counter.

The [bulk entropy theorem](../../bulk-entropy.md) connects Snaperz to a symbolic
gap shift. Every jointly stationary, spatially ergodic finite-mean law
below density one has zero temporal entropy. Every density above one
admits a mixing positive-entropy law, including a density-two example
with zero mean current. Critical density and the supercritical geometric
product law remain open. Five new tests and all 36 related tests pass;
the [audit](../../results/bulk-entropy.json) includes 4266 independent inverse
sweeps and exact cylinder certificates. The shift subsystem has trivial
exact powers, so its positive entropy is not a complexity lower bound.

The [singleton-prefix obstruction](../../wave-prefix-color.md) closes one
specific canonical bridge: prepending one singleton to any phase of a
cap-four traveling wave gives eta=1, whereas the canonical root has
eta=0. Longer prefixes and other connections remain possible.

The [universal odometer theorem](../../universal-odometer.md) resolves a
mathematical detour: almost every subcritical geometric bulk orbit
closure is addition by one on the full profinite integers. The existing
two-packet periods 6k-9 supply exact powers 3^a; together with traveling
waves they yield a silent cap-five cycle with period divisible by any
requested modulus d at width at most 4d. A compact constructor needs no
source simulation or factorization. Every root of unity occurs in the
bulk point spectrum. Six new tests and 35 related tests pass. These
are noncanonical witnesses; the canonical pulse-count problem is open.
The [audit](../../results/universal-odometer.json) checks 265 complete cycles
with 73080 reference sweeps, and compact controls up to a 4585-bit modulus.

The [four-cell exchange classification](../../four-cell-exchange.md) supplies
an exact branch-changing long-iterate primitive for E. Every positive-head
word through width four has a canonical orbit address, binary-time powers,
exact input-head sums and terminal-one observations after at most nine
construction exchanges. At mass M the only potentially long four-cell
cycles have periods M-1 and 4M-14; the latter is a cyclic counter whose
accumulated head sum is M^2-12. Every other period is at most nine.
An exact census covers the whole domain. These are exchange steps and
exchange clocks, not an identification with canonical physical pulses.
Five dedicated tests pass; growing-width exchange counting remains open.

The companion [exchange rotation chamber](../../exchange-chamber.md) extends
one piece to every width N>=2. Subtracting offsets
(N-1,N-2,...,N-2,0) makes E a cyclic rotation. Primitive periods divide N,
and a period-d cycle has exchange clock (d/N)(M+2N-3). Exact necklace
counts show that almost every positive-head state at fixed N has period N
as mass grows, with a uniform bound when M/N^3 tends to infinity. The
total exchange cycle count is asymptotic to M^(N-1)/N!. This chamber is
empty at canonical mass M=N for N>=4; four dedicated tests verify the
implementation through width 100 and huge binary parameters.

Their [joint audit](../../results/exchange-classification.json) covers 135750
states / 30168 complete small-mass cycles, 259159 clock inversions and
92368 chamber states. Binary controls use 5001-bit E times and widths
through 100. All 56 related tests pass and all nine source hashes verify.

The [suffix-extension check](../../double-one-return.md) shows that one extra
cell already changes the five-cell modular clock, even on C_6. The
broader double-one section closes, but is exactly E F_(3,1) E^-1 with
an endpoint correction to its clock. An explicit variable phase also
transports terminal-one counts to the existing two-zero section. The
adapter preserves all three required outputs but retains the old family
iteration cost. A reusable inverse-exchange constructor takes at most
N-1 inverse sweeps, with polynomial cost in binary mass. Eight dedicated
tests check literal returns, clock/count transport and huge-mass inputs.

The [reflection bridge](../../reflection-bridge.md) proves on every Catalan
state that the old contact/tree reflection K and particle reflection D
satisfy D=A^(n-1)K. A separator lemma for the positive triangular gate
word proves the identity by prime-component induction. Consequently
particle m of K(x) is particle m of A^(n-m)x, and the existing fixed-point
counts and rank constructors apply to K at phase 1-n. Seven dedicated
tests compare all states through width nine, formal commutation traces,
transferred ranks and larger structured inputs. This is a structural
identification; it does not compute the canonical endpoint or clock.

Their [joint audit](../../results/reflection-return.json) checks 23713 Catalan
reflection states, 116279 inverse-exchange inputs, 3002 arbitrary-mass
first returns, 6917 Catalan count transports and 139 supplied fixed-point
ranks. The large controls reach 1002-bit mass. All 92 related tests pass,
and all 17 source hashes verify.

The [nine-cell subtraction passage](../../nine-prefix-four-subtraction.md)
gives an exact long first-core return with both endpoint branches,
elapsed clock and terminal parity. In shifted coordinates its endpoint
is the modular matrix [-1,1;1,0] up to a common sign; the square is the
inverse of the usual Arnold cat-map matrix. It transports a gcd and
a quadratic congruence between two specified sections. This is one
certified passage, with 432 ordinary return controls, not a whole-orbit
conjugacy. Closure of these weighted section maps remains unresolved.
The underlying [nine-cell controller](../../nine-prefix-four-controller.md)
handles 63 modes, including twelve with competing two-pair translations.

The [102-core-return continuation](../../nine-prefix-four-source-return.md)
proves one unbounded first return to the original X section, with a
quadratic clock and exact terminal parity. Its endpoint is an affine
shear, and it changes the residue class needed for that branch. The
earlier transported gcd also changes on this longer return, so it is
not a global invariant. These results are retained as fixed-width
structural checkpoints; the main research focus is being redirected
toward a uniform reduction acting on canonical inputs.

The [eight-cell prefix counter](../../eight-prefix-four-interval.md) computes
complete primitive periods and terminal-one counts from (1,1,1,1,a,b,c,d)
for every nonnegative suffix, in polynomial bit cost in binary mass.
The [controller](../../eight-prefix-four-controller.md) reduces the problem to
two coordinates below sixteen. Its first returns form a finite interval
permutation with affine weights at fixed mass. Construction uses at most
82560 charts, independently of mass. The audit checks 1935 native boxes,
250 ordinary cycles and three complete binary-input counts. Generic
models can be large: one checked construction has 44789 pieces, and its
full weighted summation remains an expensive benchmark. This theorem is
restricted to the fixed eight-cell prefix family.

Its [all-width prefix adapter](../../prefix-four-return.md) proves the
two-or-four head-one-return rule for every suffix width, with exact
clock and terminal-one phase corrections. The positive branch is
conjugate to the existing F_(7,5), so this connection retains the earlier
iteration problem. Twenty-three related tests pass.

The [four-one-prefix counter](../../seven-prefix-four.md) now computes every
primitive period and terminal-one count from (1,1,1,1,a,c,d), for all
nonnegative a,c,d, in polynomial bit cost in binary mass. Its exact
first-return map has a closed rotation interior and a complement with
26 interval charts. This settles the entire b=1 Q family. The combined
`seven_boundary_prefix_counter.count` completes 1751 of 1830 mass-64
sources, adding fourteen periods and retaining all preceding complete
answers. Forty-two related tests pass, with 311 unbounded return rules,
8216 ranked-state controls and 407 ordinary cycles. The family also has
an unconditional O(M^2) period bound. Growing-width canonical counting
and the remaining b>=2 stops are open.

Four [additional corner passages](../../seven-boundary-corner-transfers.md)
now certify the complete first Q return for every b>=18 in Q(b,2,1)
and Q(b,2,4). Enable `three_lower=0, extra_transfers=True`. Corner
profiles use modulus 36 to sum a nine-unit transfer exactly. At mass
64, 1737 of 1830 Q sources give complete periods, retaining all earlier
complete answers. Thirty-four related tests and the full source census
pass, including binary controls with 2018- and 2019-bit periods. The
remaining b=1 stops led to the complete reduction above. The separated
Q(1,0,c) family also uses its independent formula p=lcm(6,c+1).

The [full three-unit transfer](../../seven-boundary-three-extension.md) is now
integrated with the explicit option `three_lower=0`. It closes the
previously stopped Q(19,3,30) and Q(21,7,24) computations, with periods
18576 and 28028. At mass 64, 1583 of 1830 Q sources now yield complete
periods: 96 additional completions, with all earlier answers retained.
Twenty-four related tests and the full mass-slice comparison pass.
The remaining corner profiles and growing-width goal stay open.

The [certified corner continuation](../../seven-boundary-corners.md) closes
the previously stopped Q(5001,3,4992) computation: its primitive period
is 425027303144, with 212377550 terminal-one visits. The constructor
combines native unbounded corner rules with interval first-corner
passages. At most 972 corner attempts give a complete period or the
exact first uncertified corner, in polynomial bit cost in binary mass.
Sixteen related tests pass; all 1830 mass-64 Q sources agree with an
independent walk, and a 1007-bit parameter gives a 3020-bit period
through 24 corners. Some profiles still stop, so complete seven-cell
coverage and growing-width canonical counting remain open.

The [threshold-eighteen extension](../../seven-boundary-threshold.md) expands
the seven-cell counter to every Q state with b>=1 and at least two
parameters >=18. The bulk formulas remain unchanged; 945 certified face
rules supply the larger domain. At fixed mass the unresolved corner
bound falls from 12288 to 972. Two previously stopped queries now give
complete primitive periods, 2387601371 and 17259012. Thirty related
tests pass; the new audit checks all 894 admissible mass-64 sources,
every face rule and binary controls. Use `bound=18`; the default remains
64. The outgoing corner returns and growing-width canonical goal remain
unresolved.

The [seven-cell interval component counter](../../seven-boundary-interval.md)
now computes either a primitive period or the exact first-corner passage
from every Q state with b>=1 and at least two parameters >=64. It builds
a forward-closed collection of charts, cuts the query's incoming edge,
and sums polynomial source weights on the marked component. Total cost,
including construction, is polynomial in binary mass. Five tests pass;
the audit checks every admissible source at mass 160, ordinary cycles
and passages, and binary controls with 2703-bit periods. One first-corner
query represents a 1007-bit number of section visits using 84 charts and
89 reduction rounds. Corner outgoing returns and the growing-width
canonical counter remain open.

The [seven-cell interval-return construction](../../seven-boundary-section.md)
now combines the face rules and bulk passages into positive first returns
to Sigma={Q: min(b,a,c)<64}. With mass fixed, source charts use one
integer parameter modulo 120. Endpoints remain interval isometries, and
clock degree is at most three, with a uniform bound of 600 raw pieces per
chart. All 22920 charts compile at both tested masses, including a
1001-bit mass. Four tests, 3214 numerical passage comparisons and 46
ordinary first-return replays pass. These native weighted maps now feed
the component counter above; corner sources remain unfinished.

The [two-large-parameter Q-return theorem](../../seven-boundary-faces.md)
completes all three small-coordinate faces with b>=1 and the other two
parameters at least 64. Its 956 unbounded rules use modulus four except
at a=3 and a=7, where modulus twelve is needed. Five tests and an
[audit of every rule](../../results/seven-boundary-faces.json) pass, including
7796930 ordinary sweeps and 956 binary controls. Together with the bulk
table, this gives every first Q return with at least two large parameters.
The remaining corner cases have two small parameters. A separate
[thin-transfer extension](../../seven-boundary-thin-transfer.md) resolves some
of them, but a closed orbit counter is still missing.

The [seven-cell bulk passage theorem](../../seven-boundary-bulk.md) now counts
from every Q(b,a,c)=(1,1,b,1,a,c,1), b,a,c>=64, to the first Q visit
with a small parameter, or through its primitive cycle if it stays in
the bulk. Sixty-four unbounded residue rules give parameter permutations
plus shifts: 38 residues have bounded controller closure, and 26 drift.
Full intermediate guards and invariant controller weights let one division
sum all drift repetitions. Query work is polynomial in binary mass, with
at most twelve explicit Q return evaluations. Eleven tests, a
[128-return audit](../../results/seven-boundary-bulk.json), and a
[128-passage audit](../../results/seven-boundary-bulk-passages.json) pass.
Small-coordinate closure and growing-width canonical counting remain open.

The [nested boundary passage and a=3 compiler](../../seven-boundary-outer-return.md)
now resolve the two residue cases that repeated long arithmetic passages.
Two proved parameter rotations combine into a four-unit transfer with
clock ((M+8)^2+4)/2, avoiding the boundary throughout. One division sums
all outer repetitions. A compiler using residues modulo twelve then proves
153 complete first-return rules for (1,1,b,1,3,c,1), b>=18,c>=19,
including cubic clocks. Eight tests and a [306-return audit](../../results/seven-boundary-a3-rules.json)
pass, with seventeen source hashes. Targets can have a=2 at new b residues,
so closure and complete-period counting remain open.

The [boundary reset compiler](../../seven-boundary-reset-rules.md) constructs
complete positive first returns for (1,1,b,1,a,c,1), b>=18, a=4,5,6,
c>=19. Its 49 unbounded residue rules have affine endpoints and
degree-two clocks, with at most 148 operations and four arithmetic jumps
per symbolic branch. Query work is polynomial in binary mass. An
[ordinary audit](../../results/seven-boundary-reset-rules.json) checks 768 first
returns covering every rule; all twelve related tests pass. These rules
cover the three small-coordinate cases missing from the previous boundary
theorem. Their targets leave the source domain, so period counting still
requires a closed collection of return rules.

A [third boundary transfer](../../seven-boundary-three-transfer.md) now replaces
sixteen head-one returns by a three-unit shift, with clock 2M+21 and
fifteen terminal visits, on an unbounded domain. It avoids the boundary
throughout, so repeated passages can be summed exactly. Three tests
include 320 ordinary passage replays. It is now incorporated in the
modulo-twelve compiler above, together with the subsequent outer transfer.

The [seven-cell boundary-cycle theorem](../../seven-boundary-cycles.md) closes
one of the five original channel residue classes. For
Y=(1,2,0,2,4q,A,4), q>=5 and A>=20 divisible by five, the primitive period
is (A/5+1)[q(4q+A+21)+5] and the terminal-one count is q(A+5)+1.
The broader theorem gives two disjoint cycle families whose boundary map
is a decrement modulo an explicit integer. Eight unbounded identities
prove first-return minimality. A [complete-cycle audit](../../results/seven-boundary-cycles.json)
checks 96 ordinary replays, all 560 boundary states and 32 first boundary
root visits, with thirteen source hashes; all nineteen related tests pass.
These are exact binary-mass counters for unbounded
seven-cell families. Canonical membership, the other four channel
residues and complete seven-cell coverage remain open.

The [polynomial-weight interval counter](../../polynomial-interval-orbits.md)
now handles dense integer-polynomial weights with polynomial dependence
on their degree and coefficient bit lengths. Transfers preserve degree
and the four-piece growth bound. The proved seven-cell channel compiles
to five reflected pairings and ten quadratic-weight pieces at arbitrary
binary mass. Eight counter/compiler tests and the original affine/six-cell
tests pass, including degree 32 on a 1001-bit interval. An independent
[audit](../../results/polynomial-interval-orbits.json) also checks the first three
return-gap moments on a complete native six-cell orbit and a binary-mass
product family, with sixteen implementation hashes.

The [seven-cell continuation theorem](../../seven-channel-followup.md) covers
every endpoint of that channel. Depending on a small final coordinate,
one or two further first returns exchange a large coordinate with a small
one, with exact clock and visit counts. The connected paths compile
to thirteen pairings and eighteen polynomial-weight pieces, and their
complete output needs at most five pieces even at 1001-bit mass. Five
tests include 320 ordinary first-return replays and four unbounded symbolic
identities. These thirteen pairings represent the initial native paths;
the separate boundary theorem above closes one residue class. The path
compiler itself does not represent complete ordinary periods.

The [seven-cell nested channel](../../seven-cell-nested-channel.md) gives exact
first entrances and positive first returns to a section with only two
large tail coordinates. One division removes both an unbounded controller
lap and an unbounded number of such laps. Its genuine section-return
family has elapsed time 9r^3+35r^2+9r+23, terminal-one count 5r^2+4 and
an explicit endpoint. On fixed-mass residue charts, the endpoint is an
interval isometry but the clock is quadratic: affine weights would require
Omega(M) pieces. Seven tests and a separate 837-case literal branch audit
pass. Polynomial-weight integration is now implemented above; coverage
of other seven-cell returns and the growing-width problem remain open.

The [six-cell interval counter](../../six-cell-interval-counter.md) now computes
the primitive period and terminal-one count of every six-cell state in
polynomial work in binary mass. It constructs the induced interval map
and selects its orbit using affine weights, without iterating either the
section orbit or the ordinary cycle. A 1001-bit mass control has a 1002-bit
number of section returns. This completes a fixed-width counting algorithm;
the growing-width canonical problem remains open.

The [affine interval-orbit counter](../../affine-interval-orbits.md) extends
interval-pairing orbit sums to piecewise affine integer weights. Exact
arithmetic-progression transfers preserve a four-piece growth bound,
giving polynomial work in the binary interval and description sizes.
The full counter and marked-orbit query are implemented and tested, and
are integrated with the six-cell section compiler.

The [six-cell arithmetic section](../../six-cell-arithmetic-section.md) compresses
unbounded passages into exact endpoints, clocks and terminal-one counts.
A 741-box proof reduces the remaining six-cell dynamics to a section with
one free integer at fixed mass, plus smaller systems and short cycles.
Its original counter uses O(M polylog(M)) work; the completed interval
integration above replaces that section loop with polynomial work in
log(M+2). Neither result settles growing width.
Its [audit](../../results/six-cell-arithmetic-section.json) covers 1947792 states,
53116 cycles and 232841 first passages, plus 741 binary box controls and
four section returns with 2000-bit clocks. All 26 related tests and eleven
source hashes pass.

The [complete five-cell classification](../../five-cell-dynamics.md) extends
the arbitrary-binary-mass solver to every state of width at most five.
A 73-box exact symbolic certificate proves that only two smaller embedded
systems and the known quadratic family have unbounded head-one section
cycles; all remaining section cycles have at most six states. Periods,
membership, powers and terminal-one counts require no mass-sized orbit.
The quadratic family accounts for every period above max(M+9,2M-4),
and gives the exact maximum period for every M>=6. This is a complete
fixed-width base case, not an unbounded-width canonical counter.
The [audit](../../results/five-cell-dynamics.json) checks all 435897 states and
14007 cycles through mass 32, plus 77 binary controls with masses up to
1004 bits and a 5001-bit time. All 21 related tests and nine source
hashes pass.

The [boundary-return follow-up](../../quadratic-five-cell.md) solves a
five-cell family whose physical periods are quadratic in binary mass.
For P(a,b)=(1,1,a,1,b), its first return is addition by two modulo M-4,
with two exceptional clock weights. Arithmetic residue counts give
primitive periods, clock inversion, membership, long powers and exact
terminal-one counts without listing the M-4 return states. Odd M gives
period M^2+M-19; even M gives two explicit quadratic periods. This is
a fixed-width family, not a formula for canonical p_M.

The companion [four-cell classification](../../four-cell-dynamics.md) covers
every state and every mass through width four, including the earlier
rotation chamber's boundary. It has an exact period census and an
eventual period-six quasipolynomial for total cycle counts. Their audit
checks 101269 four-cell-domain states, 6399 five-cell first returns,
144 complete quadratic cycles and huge binary times. All 69 related
tests pass and all ten source hashes verify.

The [rotation-chamber theorem](../../rotation-chamber.md) solves an invariant
high-mass family by a weighted cyclic word. It provides exact membership,
long powers, elapsed clocks, terminal-one counts and the entire period
census without orbit discovery. At each fixed width N>=2, a proportion
1-O_N(1/M) of mass-M states have primitive period M+2N-4. For N>=3 the
total mass-shell cycle count is asymptotic to M^(N-2)/(N-1)!.
This is a fixed-width theorem: the chamber is empty on the canonical
diagonal M=N for N>=4. Its terminal occupancy reaches at least two
within every three states when N>=5, so it also does not hide the long
quiet waits in the current counter. The audit verifies 50043 chamber
states, 26312 full-shell states, and masses above 1000 bits with
1201-digit clocks. An explicit density bound also gives probability
tending to one uniformly when M/N^3 tends to infinity.

The [binary-mass retiming algorithm](../../binary-mass-retiming.md) evaluates D
in polynomial work in width and the bit length of total mass. It unfolds
the proved creation recursion and replaces saturated injection runs by
one addition. On Catalan inputs it retains O(n^2) gate work and reduces
the audited width-69 complete counter from 34042570 to 32800022 local
gates, with the same half-orbit traversal and exact pulse count.

The resulting [mass-shell reflection theorem](../../mass-shell-reflections.md)
gives positive binomial formulas for fixed points on all nonnegative
width-N, mass-M words, polynomial ranking and unranking at binary mass,
and an exact count of the cycles preserved by reflection. Their joint
width/mass generating function is rational. Total-cycle parity and the
full mass-shell permutation sign reduce further to bitwise tests. This
domain is larger than the Catalan domain; the theorem does not select
the canonical endpoint or its clock. The audit checks 100947 words,
6830 fixed ranks, 5249 cycles, 36 huge-mass supplied ranks and six full
canonical controls, with all ten source hashes verified.

The [independent-product reflection theorem](../../reflection-products.md)
solves endpoint pairing and its elapsed clock on certified independent
blocks. A finite cyclic-group calculation gives exact orbit membership,
counts and ranks the reversible cycles, and constructs their paired
endpoints with terminal-one counts. Component discovery and validation
are charged. An audited 240-cell deficient forest uses 3624 stored
component states to construct an interval of 835249653664826400 sweeps
with 129730265356451760 terminal-one visits, without replaying it. The
canonical orbit admits no proper permanent independent cut, so extending
this construction requires an actual boundary-interaction rule.

The [family parity theorem](../../family-cycle-parity.md) extends the existing
tree-contraction sign result to every F_(d,q). For n>=2 the total number
of cycles has parity q[n is a power of two]+d[n+1 is a power of two]
+[n+2 is a power of two]. It also gives the parity of even-step and
odd-clock cycles and a cancellation in the clock-signed determinant.
These bits take time linear in the input bit length. They concern all
cycles together and do not recover the canonical period. The two new
constructions have twelve dedicated tests; all 39 related tests pass.

The [reflection-pair order](../../reflection-order.md) extends the fixed-point
constructor to polynomial-time ranking and unranking of the full Catalan
domain. In these coordinates D has at most two interval-isometry pieces.
The companion H=A^-1 D remains expensive: lexicographic fallback forces
Theta(C_n) pieces, while using the new order recursively forces at least
1+g(n-11,1,1) pieces for odd n>=11, with exponential limsup growth.
Two four-cell seeds certify the second obstruction. These results exclude
explicit interval-pairing inputs in the two specified orders, without
assuming anything about canonical period growth. They leave other orders,
implicit recursion and canonical-only constructions open. The audit checks
237140 state/phase/order cases, 660 small witnesses, 18 large witnesses
through width 201 and 64 supplied-rank queries. Canonical membership and
the clock along the root component remain unresolved. All 37 related tests
pass, including nine dedicated to the new construction.

The [recursive fixed-point theorem](../../reflection-fixed-points.md) counts
and constructs both reflection endpoint sets without orbit traversal.
Their generating functions are algebraic; all counts through width n
take O(n^2) integer arithmetic operations. Exact ranking data can be
built in polynomial work. It also counts the F_(d,q) cycles preserved
by C_d: (|Fix(C_d)|+|Fix(A^q D)|)/2, depending only on the parities of
d and q. This counts a specified class of cycles, not their lengths.
At residual width 34 there are 22580402265772 C_31-fixed candidates,
while the canonical family cycle has 936 states. Their exponential
growth rate 2 sqrt(2) excludes listing all candidates as a subexponential
method; implicit use of the recursion remains open. Eight new tests
and an audit of 118570 membership cases, 72 complete small family
instances, and 36 large supplied-rank constructions verify the result.
Twenty-eight related tests pass. Canonical membership and the elapsed
clock to its particular endpoint remain unresolved.

The [family reversor](../../family-reversal.md) extends particle retiming to
arbitrary mass and proves that C_d(a,z)=(a,A^d D(z)) reverses every
F_(d,q), independently of q. It preserves the head and zero-prefix
sections; the normalized section reversor is C_(d+2r), with an exact
endpoint correction for return clocks. This yields a complete canonical
counter that stops at a reflection-fixed vertex or edge after ceil(K/2)
family steps and recovers the physical midpoint by a short rewind.
At width 50 it uses 468 family steps, 15 midpoint rewind sweeps and
8144840 total local gates, versus 21735390 for the previous family
counter including its replay. Twenty related tests pass; the audit covers
8007 arbitrary-mass sources, 20550 family-map cases and 576 section-return
pairs, plus independent canonical counts through selected width 69.
The saved work is real but the method still traverses half an orbit;
its per-step reflection cost can grow quadratically in residual width.
The failed single-exponent return formula remains false.

The [bulk power theorem](../../bulk-power.md) gives exact endpoint and
occupancy-one counts for a typical stationary bulk cell at binary time T.
For each fixed rational q with 16q(1-q)<1, expected bit work is O(log T),
including exact component sampling. Every rational q<1/2 has a sublinear bound
in T. The unbounded component-size tail is included analytically; large
samples are not discarded. The same renewal structure proves zero
metric entropy, rational pure point spectrum, and a common infinite
adding-machine orbit closure for almost every subcritical configuration.
Six new tests and an audit of 121,256 queries plus 1,930 uncapped samples
verify the algorithm; sixteen related tests pass. A canonical width-50
control still spends 439,822 sweeps discovering its period. This is an
average-case bulk result, not a canonical counting algorithm.

The [crossing-time duality](../../crossing-duality.md) turns first-passage
times of the inverse trajectory into states evolving by the forward
sweep. Its retiming involution reads particle m from inverse time m-1,
using exactly (n-1)^2 local gates. On the canonical orbit, particle m
has identical positions at times t and n-m-t. Supplied inverse intervals
become forward intervals with the same duration and an exact terminal
count correction from two short end windows. Reversibility was already
known; the result identifies the event clocks and every particle's
reflection phase. Seven dedicated tests and an independent audit check
over a million first passages, 10,266 intervals and 29,096,329 canonical
particle reflections. Nineteen related tests pass. The transformation
preserves width and time, so a smaller closed return problem is still
needed for a subexponential counter.

The [canonical ramp simplex](../../canonical-ramp-simplex.md) forces every
convex sound filter to retain at least 2^floor(n/3) Catalan states,
independently of canonical period growth. Exact triangular rounding
constructs the witnesses from only a linear number of inverse sweeps.
Even after the native sector test, 2^(2 floor(n/10)) states survive at
even widths, with at least half provably foreign for n>=10. This excludes
convex filtering followed by full survivor enumeration; it does not
exclude symbolic aggregation or nonconvex filters. Six dedicated tests
and an audit of 27,300 certificates, all 290,511 Catalan states through
width twelve, and six width-1,000 certificates verify the construction.
The initial lecture hall shortcut failed an independent gate check and
is explicitly withdrawn. This closes the geometric detour; long-return
clock transformations remain the main unresolved task.

The [parking-current theorem](../../ring-parking.md) relates every ring state
of mass at most width to a genuine abelian parking process. Its firing
vector u satisfies u(Fx)=u(x)-f(x)-[x=all ones]1. Hence signed edge
currents are bounded endpoint differences until all-one absorption;
every nontrivial critical cycle has zero net current. The ordinary
Catalan inverse is the same local height update with its last height
pinned, and the pinning amount is the terminal-one observation.
The identity also gives exact uniform-initial long-time currents from
the all-one basin sizes. Six tests and an audit of 250,952 states and
643,837 canonical sweeps verify the connection; 49 related tests pass.
Parking counts net transport, so its small odometer does not bound the
Snaperz clock or compute the canonical period.

The [ring transport theorem](../../ring-transport.md) completely characterizes
states whose zeros translate left every step. Adjusted occupancies turn
this sector into labelled parallel exclusion, with conserved necklaces,
an exact primitive period and linear-work endpoint/one-visit queries at
binary-supplied times. Orbit membership and its exact time offset reduce
to necklace matching and one modular equation. Six tests and an audit
of 665,873 states verify the characterization, periods, counts and flux;
a 100,003-cell query handles a ten-billion-step period without building
the orbit. This sector has mass at least width and excludes the canonical
ring embedding. At critical mass its only nonconstant states are the
three phases of repeated (0,1,2). This is a proved transport connection,
with collision dynamics outside the sector still unresolved.

The [spatial-period theorem](../../ring-spatial-basin.md) proves that one ring
step can only preserve or halve primitive spatial period. Its odd part
is invariant, reducing all-one attraction at width N exactly to width
2^v_2(N). A complete 16-cell catalogue has 772 rotation classes and
12,195 states, with collapse times up to 623. It supports exact powers
and observation parity for repeated inputs at binary-supplied times,
and complete basin membership at every width not divisible by 32.
Quiet-cut masks recover the existing initial-return clock and certify
the repeated 16-cell block's 303-step inverse collapse. Seven dedicated
tests and 37 related tests pass; independent audits check 141,538 power
and phase queries and 260 arbitrary-suffix intervals. That reverse
interval does not compute the long forward canonical gap. The exact
boundary correction can change spatial period, identifying where the
ring reduction stops applying to the ordinary counter.

The [ring predecessor theorem](../../ring-predecessors.md) embeds every width-n
Catalan orbit exactly into a ring of n+1 cells with one missing unit.
At equal mass and width, a three-state carrier constructs all predecessors
in O(N) gates; there are at most three. A weighted cycle-matching formula
counts each indegree at every mass. At criticality the nonunique cases
are exactly binary height profiles, with the parity of their number of
minima deciding zero versus two predecessors (all ones is explicit).
Seven ring tests and 30 related tests pass; an independent audit checks
227,238 graph states and all 8,178 exceptional-section sources through
width twelve. This section contains the entire noninvertible part of
the ring graph, with exact clocks and observation parity. The canonical
width-50 audit has only six binary-height checkpoints, but one gap is
439,518 of its 439,822 sweeps. The embedding retains the period and
terminal parity without yet giving a faster way to compute them.

The [bulk renewal theorem](../../bulk-renewal.md) proves that below mean
occupancy one, stationary geometric input splits into finite Catalan
cycles separated by permanent zeros. Every finite spatial window has a
periodic history. A typical cell sees a size-biased block, sampled exactly
by a marked Galton--Watson tree; its mean width is
2q(1-q)/(1-2q)^2. Such a stationary finite-block partition is impossible
at or above density one. Ten tests and a charged audit cover 203,385
inverse cones, 52,731 marked-tree probabilities, and 2,200 uncapped samples.
The critical bulk dynamics and canonical counting remain open.

The preceding [bulk stationary-law detour](../../bulk-stationary-law.md) classifies every
i.i.d. invariant law of the infinite inverse rule. With positive zero
probability it must be geometric; without zeros it is pointwise fixed.
Geometric product laws have zero mean mass current at every density,
and a preceding 00 gives an exact forward inverse with exponentially
tailed lookback. Five exact tests cover finite gates, cylinder counts,
flux moments, and both inverse compositions. This connects Snaperz to
independence-preserving local maps, without identifying an integrable
system or supplying a canonical period algorithm.

The [inverse defect timer](../../inverse-defect-timers.md) gives a new exact
arbitrary-prefix return transformation. For a large root followed by a
separated singleton, one parity bit decides between a known clock and
a strictly longer wait. The successful branch has a proved endpoint
composition; it also yields q((2,0)^k||1^L)=4k+2L-1 for k>=1,L>=3.
Its endpoint constructor saves a constant factor in gates on that family,
but the intervals remain linear in width. Canonical audits resolve short
queries and leave the long deficit-one waits open. All 26 related tests,
14,184 prefix/timer cases and 320 repeated-pair controls pass.

The [exception sampler](../../exceptional-return-sampling.md) now conditions
uniformly on failure of every known minimum-clock case. It needs fewer
than sixteen proposals and fewer than 1,024 return sweeps in expectation,
uniformly in width; rejected proposals are included in its expected
O(n) coordinate work. The exception density has a proved large-width
limit near 0.56234 percent, enclosed by exact finite-window polynomials.
All 23,714 small section targets, exact conditional bridge multiplicities,
and 432 sampled labels through width 4,096 are independently checked.
This supplies focused transformation examples, not canonical phase
samples or a solution of the long canonical waits. The two equal
width-50 gaps are explained by an existing shared-suffix rule.

The [exact section sampler](../../section-return-sampling.md) generates a
uniform terminal-one state and its next-return endpoint, clock, and
parity in expected O(n) coordinate work. The expected clock is less
than four at every width. Conditioning on at least L trailing ones
gives a bound below 4^L and permits harder inverse-return sampling.
Censored cases retain a strict clock lower bound. This supplies exact
research labels without a state-space catalogue; it is not a sampler
of canonical phases or a solution to their long waits. The audit checks
47,428 section edges and 2,432 samples through width 4,096.

The preceding [terminal correlation theorem](../../terminal-correlation-boundary.md)
connects the Catalan ensemble to a positive Fourier measure whose atoms
are dense on the unit circle. Its correlation generating function has
a natural boundary, excluding every finite polynomial-coefficient
recurrence in time, including signed linear transfers. The argument
also applies to positive mixtures of canonical cycles alone. Short
root ramps independently certify nonsingular observation matrices of
every size. This does not establish a recurrence obstruction for p_n
as a function of n or a faster canonical counter. Exact finite checks
cover 827 cycles through width ten and canonical widths through 24.

The preceding [three-periodic window classification](../../terminal-three-windows.md)
now gives closed formulas at every horizon. A k-bit two-one pattern
has exactly C_(n-k) or C_(n-k+1)-C_(n-k) width-n realizations, depending
on its phase. A finite carrier certificate proves a unique inverse
suffix at every depth, avoiding growing suffix enumeration. The old
sharp witness is the unique longest-run state, with only two small
exceptions when one-one patterns are included. Exact endpoint families
retain the ordinary clock and terminal parity. Their duration is at
most n, so the canonical period problem remains open. Independent
checks cover all states through width ten and 2064 prefix intervals.

The preceding [Catalan Boltzmann law](../../terminal-boltzmann-law.md) proves the
terminal-window polynomial cancellation at every horizon. Including
the silent empty state, every word count has generating function
C(z)Q_w(z), with deg Q_w<=|w|. The uniform-large-width terminal limit
is exactly a mixture assigning each finite Catalan state x probability
4^(-|x|)/2. Its histories are periodic almost surely, its entropy rate
is zero, and its infinitely many periodic components exclude every
finite-state homogeneous hidden Markov model. This concerns the full
ensemble, not the canonical orbit. An incremental inverse frontier
reduces horizon-ten construction from 3,116,628 inverse gates to
708,888, but keeps exponential worst-case growth. Independent forest
and physical-state audits verify the implementation. No subexponential
canonical counter follows.

The preceding [terminal-window detour](../../terminal-window-counts.md) gives exact
all-width counts for every fixed binary observation word. The inverse
light cone has only k cells for a k-bit history. Ballot completion counts
give a generating function P(z)+Q(z)C(z), and the possible words stabilize
at every width n>=k+1. Section gaps 3,5,7 are impossible on every Catalan
cycle; 9 is the smallest odd nonunit gap, attained on a foreign width-five
cycle. Uniform-Catalan limiting window probabilities are multiples of
4^(-k). An explicit Doob transform of a geometric random walk samples
that limiting law exactly in polynomial expected work, although exact
enumeration remains exponential in k. This law is neither first- nor
second-order Markov. Seven tests and complete physical domains through
width eleven verify the formulas. These are full-domain results, not
canonical phase statistics or a period-counting algorithm.

The preceding [output-aware layer compiler](../../unary-layer-compiler.md) constructs
repeated-input sweep powers without enumerating the complete unary orbit.
Each new layer inspects at most four local states and carries its emitted
words in a charged shared grammar. Queries return erasure endpoints and,
after exact flushing, ordinary endpoints, elapsed time, and terminal-one
counts. The all-one input gives actual canonical intervals at arbitrary
width, including widths supplied in binary. All 24 related tests and
9408 physical interval controls pass. Grammar growth and the explicit
temporal layer loop remain: even a supplied width-50 period hits the
50000-node cap after 4027 of 439822 layers. No complete counting speedup
or subexponential bound is claimed.

The preceding [dyadic spatial-period theorem](../../unary-dyadic-periods.md) proves
that a depth-t sweep cascade driven by any repeated binary block has
eventual input-copy period dividing 2^t. A complete 63-map monoid
certificate and an induction give at most 5*2^(t-1)-1 configurations
before repetition for t>=1. This concerns spatial repetition, not ordinary
Snaperz periods or a doubling law for erasure clocks. The accompanying
[residual continuation](../../terminal-three-residual.md) computes H(X)=237197,
extends the exact witness clocks through width 190, and isolates the
next 72-cell job. All 42 related tests and both charged audits pass.
The canonical subexponential counter remains open.

The preceding [witness erasure reduction](../../terminal-three-erasure.md) computes
an exact half-width endpoint after n steps for the sharp terminal family.
Three certified block transformations then give
G^(n+81)(x_n)=D^floor((n+1)/48), with |D|=24, proving affine erasure-clock
plateaus across 48 consecutive widths at every scale. The next pairing
fails, but a more general exact transformation survives: after n+9988
steps the endpoint is a fixed 36-cell prefix followed by copies of a
24-cell tail. Compressed queries need only integer arithmetic. All 33
related tests and an independent audit through width 200 pass. The
prefix clock initially exceeded a 200,000-step cap; the continuation
above now computes it. The canonical counter is open.

The preceding [terminal-pattern theorem](../../terminal-three-barrier.md) proves
that a width-n trajectory matches any nonconstant three-periodic terminal
word for at most n+1 observations. An explicit erodible family attains
this bound at every width, with an O(n^2)-gate constructor. Hence terminal
period three is impossible even when the full state period is larger.
Every erodible cycle has at most two successive one-particle extensions
preserving its entire projected ordinary history; every infinite such
chain is silent. Twenty-five tests and the complete domain through width
ten pass. The canonical counting objective remains open.

The preceding [contact-torsion result](../../period21-contact-torsion.md) finds a
width-17 erodible 21-cycle where the number of balanced prefixes among
lengths 2,6,9,16 is always odd. Its contact matrix has full rational rank
and integer index two. The complete period-21 catalogue has exactly ten
torsion cycles: eight with Z/2, one Z/8 and one Z/20. A shared unit minor
proves that every sufficiently wide member instead has torsion-free
quotient Z^(n-21). Fresh all-width graphs at every smaller temporal period
prove that 21 is the first period permitting erodible contact torsion.
These congruences are orbit-specific; the canonical counting goal remains
open.

The preceding [period-21 classification](../../period21-normal-form.md) describes
every erodible state fixed by 21 sweeps at every width. Apart from 66
bounded exceptional cycles and the singleton, there is one ten-particle
prefix, one repeatable 21-particle block, and 92 possible endings. State
counts repeat every 21 widths from width 35 onward and never exceed 252.
Every added block costs exactly 63 erasure sweeps; completion endpoints,
clocks and terminal parity have exact compressed queries. Three short
synchronizing prefixes explain the one-state completion image on every
21-cycle. The proof uses a complete graph reconstruction, and 25 related
tests plus 7,184 independent completion queries pass. This is a complete
fixed-period detour; the canonical counting objective remains open.

The preceding [particle-pump completion compiler](../../particle-pump-completion.md)
closes endpoint, clock and terminal parity on any supplied repeating
particle certificate. A query iterates a finite weighted phase map and
returns an exact compressed ordinary endpoint, with coordinate access
and a decoder. The period-21 family now gives unbounded completion
winding 3k+2 despite having a one-state completion image. A separate
theorem excludes literal repeated particle frontiers from every canonical
full-period history, since particle i has height amplitude i-1. Thus a
canonical extension must change the profile shape or clock; identical-loop
reuse cannot supply it. Twenty-four related tests and an independent
105-query audit pass. The canonical counting objective remains open.

The preceding [particle-frontier construction](../../particle-contact-transfer.md)
disproves the general erodible contact-lattice conjecture. An explicit
[family U V^k](../../period21-erodible-family.md) has width 14+21k, ordinary
primitive period 21, and erasure time 37+63k. A finite boundary certificate
proves every repetition, including an exact reduction that removes one
block and resets to phase twelve. The smallest period-below-width example
has 22 cells; complete fixed-period graphs certify minimality. The new
counting transfer uses at most binom(2p,p) frontiers and exp(O(p)) work
for a supplied temporal period p, improving the former exp(O(p log p))
construction. It agrees with fresh cell-transfer counts through period
twenty and literal Catalan enumeration through width ten. The counting
goal remains open; the new compiler above closes this family's query
interface and proves a limit on its direct canonical applicability.

The preceding [contact-lattice detour](../../contact-lift-obstruction.md) finds a
five-step full/stopped loop on six cells whose snapshots are all ordinarily
erodible, yet whose contact lattice has rank five. A sixteen-vertex fibre
graph proves that no erodible ordinary completion at any larger width can
repeat that projected history. A silent eight-cell cycle does realize it;
independent suffixes give at least 2^(N-9) width-N realizations with erasure
core exactly eight. This refutes the unrestricted controlled induction,
without itself refuting the ordinary contact conjecture. All 26 related tests
pass; the audit verifies 6,873 actual projected cycles without excluding
an erodible parent. The period-21 family above now answers the subsequent
general-contact question negatively: ordinary erodible contact relations
can persist without any missing contact.

The [coupled reach observer](../../coupled-reach-profiles.md) carries
first-contact information through the optimized coupled engine. Deferred
trees report newly reached positions into a minimum-time ledger; their
histories may overlap and arrive out of order. No extra sweeps or child
queries are needed, though metadata costs work. All 29 related tests and
the complete audit pass. Across nineteen saved powers the observer adds
6.37% selected work; adding finite guards improves neither work nor gates
on any control. At width 50, guards cost 66.6 million operations versus
37.7 million for the existing coupled counter. Both variants reproduce
33 completed canonical controls; width 69 remains capped. Keep the
observer as an exact tool and pause guard-policy tuning. The missing
counting step is a cheaper construction of the stopping clocks themselves.

The preceding [first-contact construction](../../reach-guard-profiles.md) closes
finite zero-buffer guards on smaller ordinary power profiles. Compact
first-reaching records compose through completion jumps, and a stopping
query constructs the guard without an external clock. A verified
173-sweep block absorbs 32 pulls and 19 unit emissions using 3,799 gates
versus 5,709 for literal replay. Twenty-eight related tests and the
complete audit pass. However, this variant loses to the coupled engine
on all nineteen saved powers and uses roughly twice its selected work
at width 50. Retain the exact interface as a research tool; the remaining
problem is compressing its constructed stopping computations.

The current [coupled complete counter](../../coupled-profile-counter.md)
uses deferred forest endpoints and the native floor's exact marker
histories in full profiles. Recursive children, kernel construction,
live forests and caches share one set of caps. At width 50, selected
operations fall 19.97% and 21.49% under the two existing cut policies;
local gates fall 25.63% and 27.43%. All 33 completed canonical controls
and three hard codes match independent references; 28 related tests
pass. Both width-69 attempts remain capped. Persistent kernel retention
also caps at width 50, so the default releases kernels after each
top-level reset query while retaining the ordinary child-profile cache.
The finite work savings do not remove explicit controller-return
iteration or establish a wall-time or subexponential guarantee.

The latest [mathematical detour](../../odd-cycle-wave-contacts.md) constructs
occupancy-four wave products with contact torsion exactly (Z/2)^k for
arbitrary k. Select phases by equal zero/positive residues along odd
graph cycles; graph-cut parity becomes the sole integer obstruction on
each group of head coordinates. Exact membership is one parity check
per group, and at most fifteen physical contact rows witness twice any
head coordinate without traversing the product orbit. Thirty related
tests and the independent audit pass. This proves unbounded torsion
order and rank, with exponent two, despite saturated individual waves.
These products are silent and nonerodible, with no native-sector promise;
the erodible contact conjecture was still open at that stage. The new
period-21 family refutes it; the canonical counting target remains open.

The preceding [wave-marginal detour](../../wave-contact-marginals.md) proves that
complete phase groups of the explicit cap-four waves have saturated
contact lattices, even with arbitrary common factors among their periods.
A three-time identity converts contact-row differences into compatible
signed residue marginals. Exact membership and rank use gcds, without
traversing the product orbit. A 3,981,107-cell example has known period
2,403,527,830 and contact rank 11,434; its lattice is handled through
12,463 head coordinates. Twenty-five related tests pass. These are silent
nonerodible families. They do not address the later erodible period-21
counterexample or solve the canonical counting target.

The [deferred forest evaluator](../../deferred-reset-coupling.md) now batches
ordinary child powers across multiple boundary exchanges. Each tree keeps
its own timestamp and is evaluated only when touched or returned in the
endpoint; terminal observations are flushed when the last tree changes.
Across the same nineteen cold powers, selected work falls another 18.00%
and gates 3.41%. Twenty-three related tests pass. A proved query bound
depends on initial suffix mass and unit arrivals, without multiplying by
every untouched tree. The exact same prefix controller still processes
every return, so its iteration barrier remains. A proposed 208-sweep
controller loop fails on its second lap; the bounded check is retained.
Those isolated controls preceded the complete-counter integration above;
neither experiment establishes a new canonical period.

The [coupled reset transformation](../../reset-coupling.md) now handles actual
interacting cores. A prefix kernel constructs the zero/unit input schedule
until its next pull, then reads the computed suffix head. The deficient
suffix is an invariant forest of Catalan words: arrivals graft trees,
pulls detach root children, and quiet gaps use smaller ordinary powers.
The injective open prefix map lets every kernel state be swept and stored
once. Across nineteen cold residual powers, selected work falls 28.34%
and gates 58.67%; eighteen related tests pass. Two controls are worse,
and these original controls cover isolated powers. Explicit iteration still
obeys H<=K R for K compiled states and R processed return blocks when
there is no quiet-cycle answer. The next target is a proved composition
of several coupled returns, beyond enumerating their individual pulls.

The [independent-cut follow-up](../../autonomous-cut-obstruction.md) proves a
coverage limit for autonomous prefix compilation. An explicit native
family starts with occupancies at most three, but its finest permanent
independent partition has widths (n-2,1,1). Its smallest proper
terminal-zero prefix has width n-1 and the full original period, so
listing that prefix's cycle replays the period. On nineteen actual
residual powers, ten retain an interacting component of at least 80%
of the input width. Twelve tests and independent flux checks pass.
This rules out uniform sublinear independent components on the native
domain; it does not prove a counting lower bound. Retain the compiler's
savings below and move to coupled returns on the saved 31-/32-cell cores.

The [silent-prefix compiler](../../periodic-prefix-profiles.md) now replaces
some long powers by freshly certified short surplus cycles and smaller
ordinary Catalan powers. All successful and failed probes are charged.
On the three hard deletion codes, selected work falls another 4.15%
and gates 4.29% relative to joint floors; the two complete width-50
policies save 4.06% and 4.41%. Twenty-three related tests and the matched
audit pass. At fixed prefix width, the accumulated compiler table is
bounded independently of the outer length, but recursive requests and
unrecognized powers remain uncontrolled. The width-35 control is slightly
worse, and both width-69 runs remain capped. The next target is an exact
reduction of the remaining interacting cores, with its full construction
cost included; the finite saving is not a subexponential guarantee.

The [synchronized-contact detour](../../phase-contact-torsion.md) gives native
silent families with contact-lattice torsion Z/3, Z/4 and Z/8, although
every component lattice is saturated. Their exact integer structure is
controlled by a cyclic-convolution matrix of the component's head-contact
word. Repeating component columns gives arbitrarily large widths, with
primitive periods fixed at 16, 18 and 20. Fourteen related tests and
independent scalar, determinant and integer-witness checks pass. These
families are nonerodible; the later period-21 family refutes the general
erodible conjecture. The counting objective remains open. The result identifies
why saturation needs temporal-correlation control in product arguments.

The [six-cell invariant](../../six-cell-floor.md) supplies a new conserved bit
on the native even sectors, independent of the two earlier bits. A
114-pattern set has a finite closure certificate valid at arbitrary
width and occupancy, and forces H_5,H_6>=5 at every time. Its permanent
cuts turn a previously unsplit width-26 power into widths 24 and 2.
Twenty-one related tests and the matched audit pass. Across the three
hard codes, however, gates fall only 0.140% while selected work rises
0.0447% relative to the joint-floor engine. Both width-69 attempts remain
capped. Retain the invariant as a mathematical result and the counter
variant as an experiment; seek a parameterized structural explanation
before enlarging the pattern search again.

The [joint-color height floor](../../color-floor-profiles.md) extends the surplus
factorization: every even-sector state has H_3>=2 chi+eta at all times.
The first descending crossings of every lower height are permanent,
yielding independent ordinary Catalan factors and exact marker profiles.
A nonzero color also certifies a silent balanced prefix, so native
erodibility requires both colors zero. The strengthened counter uses
10.9% fewer selected operations on the three hard codes than the original,
versus 9.5% for the surplus-one version. Sixteen tests and the matched
audit pass. Both width-69 attempts remain capped. The known-bit floor
is sharp; the six-cell follow-up above supplies stronger cuts but no
further total-work saving.

The [surplus-one factorization](../../surplus-profiles.md) supplies an exact
power transformation inside whole native color-one blocks. The first
prefix height one beyond the first cell is permanent; completing that
overfull prefix with a zero yields two smaller ordinary power problems.
The saved width-34 request splits into widths 24 and 10. Across the three
hard codes, literal gates fall by 12.2% and selected operations by 9.5%;
both complete width-50 counter policies save about 10% of selected work.
Twenty-one tests and the matched audit pass. Both width-69 attempts
remain capped, with worse outer progress for the balanced policy. A
separate constant-overhead embedding shows that the remaining no-split
class can still carry arbitrary even-sector dynamics. Higher surplus
cuts or a different core transformation remain to be constructed.

The [hard-query audit and permanent-cut theorem](../../query-costs-and-barriers.md)
identify the main cost of the three saved erasure jobs: 74--80% of literal
gate work lies in power queries longer than 100 sweeps, commonly the
435-step wait from the sixteen-cell prefix. In every color-one state,
the first balanced cut beyond the first cell is permanent; its prefix
is silent and has a saturated rank-two contact lattice. This gives a
linear-time shield recognizer without an occupancy bound. All observed
color-one requests occupy that entire shield, so their endpoints still
need a different transformation: proper-prefix completion can advance
them only one sweep at a time. Seventeen tests and independent replay
pass. The audit preserves every baseline work counter and establishes
no canonical speedup.

The [analytic-prefix follow-up](../../analytic-profiles.md) recognizes every
phase of the known silent waves in O(n) coordinate work. Explicit words
made from these waves and primitive silent three-cycles now admit exact
periods, arbitrary powers and marker profiles in polynomial bit time,
without a supplied decomposition. Their integration into the recursive
counter passes 31 tests and the matched audit, but saves only 215 sweeps
on the three hard codes while increasing selected work from 58.9 million
to 62.3 million operations. Both width-69 counters remain capped. The
next kernel search should target expensive subqueries actually present
in those hard jobs; the known silent families do not resolve them.

The [contact-product detour](../../contact-product-lattices.md) proves the integer
contact conjecture for every erodible orbit whose occupancies remain at most
four. Each cycle in the existing complete classification has a certified
unit contact minor. It also gives an exact lattice formula for independent
periodic blocks: p+q-gcd(p,q) generators replace the lcm-length row word.
At occupancy cap three, all contact lattices have an explicit saturated
integer basis and rank at most seven, at arbitrary width. The silent
cap-four waves have rank two despite unbounded periods. Thirty tests and
an independent certificate audit pass. These proved subclasses survive
the later general counterexample; the canonical counting problem remains open.

The [recursive contact-trace experiment](../../contact-traces.md) now implements
exact contact words inside the return counter, replacing eager event lists
for every initial marker. All 33 completed canonical controls and the three
saved hard codes pass; 40 tests pass with related suites. This replacement
preserves the recursive schedule and scalar sweeps. On the hard codes,
selected work increases from 58.9 million to 67.7 million operations, and
both width-69 counters still hit storage limits. Retain the verified trace
tool, but close this direct replacement as a speedup attempt. A new return
transformation must reduce the underlying construction work.

The preceding [contact-observer theorem](../../contact-observer.md) shows that the
full balanced-prefix contact history determines an erodible state and
has exactly its ordinary primitive period. Given a p-phase contact
table, all phase erasure clocks can be extracted in O(np) table work
with O(p) scratch space and no additional physical sweeps. The audit
checks every erodible phase through width twelve and larger canonical
profiles at 35, 50 and 69. Constructing the contact history remains
the unresolved cost. Necessary local bit rules admit unrealizable
histories, so a prospective compressed constructor must preserve more
than those rules.

The preceding [contact-lattice detour](../../contact-lattice.md) proves that every
erodible cycle containing a prime state has a unimodular matrix minor
among its balanced-prefix contacts. The contacts therefore generate
Z^n. The former conjecture that this holds on *all* erodible cycles would
imply period at least width; both are now false. All 2,106 erodible cycles through width
fourteen satisfy it, including 765 with no prime state, but that general
case remains unproved. The precise missing step is a dynamical
interpretation of a smaller residual integer matrix. This structural
detour does not yet shorten the canonical counting computation.

The preceding [canonical loop-marker theorem](../../canonical-loop-markers.md)
shows that proper prefix markers vanish after one lap, and the full
marker survives only within at most n-1 final phases. Their erasure-time
excesses are exactly e,e-1,...,1. It also gives an exact one-completion
counter when the root-completion endpoint lies in the short inverse tail
of the root. Twelve of 42 complete controls use that exit; all counts
match independent scalar laps. The hard width-50 and width-69 clocks
remain unchanged. General silent states realize exponentially many loop
maps, while the canonical orbit has at most 2n-1 ranked shapes. The
remaining counting difficulty lies in constructing weighted clocks.

**Current direction:** exact transformations of long return computations,
following the user's request to move the main effort away from further
filter and automaton refinements. The existing filters remain available
as supporting tools. A proposed reduction must preserve the endpoint,
elapsed time, and terminal-visit parity, and pay for its construction.

The latest [erasure-profile construction](../../erasure-profiles.md) closes the
proper-prefix completion method on mutually recursive code and power
queries. Powers retain the deletion histories of every balanced prefix,
so a jump now constructs erasure codes as well as ordinary endpoints.
Silent-prefix certificates handle nonerodible foreign suffixes. Loop
marker maps belong to the classical Catalan monoid; their stabilized maps
give every initial prefix's surviving core. Six new tests and an audit of
all 2055 states through width eight under both cut policies pass. Thirty-three
complete canonical controls and all three saved hard code inputs agree
with exact references. However, both width-69 counters hit a storage cap,
and the completed large counters are slower than scalar traversal.
Strict width reduction now has an implementation, but the number of
distinct profiles and their total cost remain uncontrolled.

The user's latest steering also welcomes mathematical detours when the
main counting route slows. The [bounded-three classification](../../bounded-three-cycles.md)
is such a result: every ordinary cycle whose occupancies always remain
at most three has primitive period in {1,2,3,5,6,15}. An elementary
boundary-signal argument gives a unique decomposition into arbitrarily
wide silent three-cycles and a tail of at most five cells. This supplies
linear-time recognition, exact arbitrary-time powers and terminal counts,
and rational generating functions for the whole class. Seven tests and
an [independent audit](../../results/bounded-three-cycles.json) cover all
1,033,411 Catalan states through width thirteen and a width-10,000 long
power. The all-width converse is new; the constituent short cycles were
known. Canonical roots above width three fall outside this class, so
the general counting objective remains open.

The [cap-four wave follow-up](../../bounded-four-waves.md) proves that this
occupancy threshold is sharp for bounded periods. At every width n>=5,
an explicit silent wave has primitive period 3n-8 and a closed formula
for every endpoint. Products of these waves have least-common-multiple
periods and retain direct arbitrary-time powering. Their maximal periods
at total width N grow as exp(Theta(sqrt(N log N))), through an explicit
connection with permutation orders and Landau's function. This upper
bound applies to the constructed family, not all cap-four cycles.
Six tests and a [charged audit](../../results/bounded-four-waves.json) verify
127 component widths and a 5,450-cell product with a 315-bit period.
These cycles are noncanonical; a useful algorithmic continuation must
handle an actual terminal interaction, beyond independent silent blocks.

The [wave/suffix return identity](../../wave-suffix-return.md) now handles one
such interaction with an arbitrary suffix. A wave crossing a k-cell
background absorbs the suffix's current head and returns in exactly
3k-5 sweeps. Its endpoint and terminal count reduce to two ordinary
powers on suffix widths m and m-1, with deficits explicitly retained.
Six tests and an [independent audit](../../results/wave-suffix-return.json)
check 18,498 explicit source intervals. One 1,008-cell control uses
65 suffix gates versus 3,015,965 source replay gates, plus endpoint
reconstruction. The returned packet can have mass m, so the single-wave
rule needs the larger-packet extension below.

The [closed packet counter](../../packet-return-counter.md) supplies that
extension when k>=m+2. A mass-h packet forms a moving train, injects
h-1 units into the suffix, and returns in exactly 3k+h-6 sweeps. The
first-return map closes on C_(m+1)-C_m controllers, yielding exact
complete primitive periods and terminal counts in
16^m poly(m,log(k+1)) bit work. At fixed m, the period is affine on
each class of a finite congruence partition of k. Seven tests and an
[independent audit](../../results/packet-return-counter.json) check 14,583
controller states and 2,190 complete source cycles, including every
intermediate phase's first-return condition. The packet closure problem
is resolved on this promise; canonical coverage remains missing because
these prefixes have color one. The general counting objective stays open.

The [canonical coverage audit](../../canonical-packet-coverage.md) now tests
using packet returns inside balanced suffixes. At even width, a local
consequence of the alternating-sector theorem excludes every packet
section. An arbitrary packet phase must receive incoming contact before
its next section return. Odd-width canonical states can support complete
quiet packet returns: one width-35 entrance admits three returns over
48 sweeps with 24 terminal visits. Across complete canonical orbits at
widths 6--35, 230 of 893 candidate returns are safe, covering 1,762 sweep
positions. All guard and shorter-power work is charged, and every
candidate is checked by independent full-state simulation. The literal
prefix guard still costs one sweep per elapsed step. This closes the
quiet-boundary transfer attempt as a main counting route; a continuation
needs incoming interactions or a different canonical reduction.

The [incoming-wave identities](../../wave-arrival-absorption.md) handle one
class of those interactions: at an explicit phase condition, a wave
absorbs the incoming singleton into a wave one cell longer. Arbitrary
supplied arrival gaps are handled arithmetically. Repeated arrival--idle
pairs also have an exact larger-packet formula, with full terminal
counts reduced to one shorter suffix power. Two canonical odd-width
controls each absorb two genuine incoming contacts. Twenty-one tests
and an independent charged audit verify these rules.

The same analysis strengthens the even-width limit substantially:
**no phase of a closed packet with background width at least five
can occur anywhere in an even sector state**. Its first five cells
already violate both possible pair alignments. The complete constant
boundary case leaves only four small phases, all requiring immediate
interaction that exits the family. Thus changing the phase or incoming
schedule cannot give all-width coverage through this represented
family. Keep the identities, but require a sector-compatible state
family for the next counting construction.

The [cap-four sector theorem](../../sector-bounded-four.md) now classifies
the possible periods in one such native domain: every even-sector cycle
whose occupancies stay at most four has primitive period 2, 4, 6 or 12.
An exhaustive local certificate closes on 112 boundary profiles and
propagates twelve-periodicity to arbitrary width. A separate verifier
uses flux equations and transitive closure; six tests and a fresh census
of 97,359 capped aligned states through width eighteen also pass.
Recognition and exact arbitrary-time powers take at most twelve sweeps.
A Dyck-path construction supplies at least C_m distinct native four-cycles
at width 12m, despite the uniform period bound. This completes a structural
detour: even canonical roots above width four are outside the class.
The [cap-five follow-up](../../sector-cap-five-witnesses.md) adds a native
eighteen-cycle at width twenty-two; silent products give period 180 at
width thirty-eight. The examples of periods eighteen, thirty and sixty
share one six-periodic head, exposing an exact driven suffix with return
period three, five or ten. No uniform cap-five bound or unbounded-period
family follows. The next useful question is whether those downstream
period multipliers admit a recursive construction, with its work paid.

The [dilation-section follow-up](../../dilation-sections.md) rejects a simple
ordinary-suffix substitution: a capped thirty-sweep interval moves between
two distinct ordinary suffix cycles. It also constructs canonical
checkpoints at every width N that are exactly one or two copies of
C_ceil(N/r). Explicit binary-tail encodings compose under nested
coarsening, retaining the remainder bits and summed clocks and counts.
Nine tests and an independent audit through width forty pass. The clock
constructor is still literal: at width thirty-nine the canonical section
has eight visits, with one gap of 705,934 sweeps. Thus the small outer
orbit has hidden essentially the whole hard return in one edge. Retain
the proved representation; the next algorithmic result needs to act
inside that gap, rather than further reduce the number of checkpoints.

The [terminal-cap maximum principle](../../terminal-cap-maximum.md) supplies a
mass-independent bound for recurrent blocks: a cell d places from a
terminal capped by b has occupancy at most b+d. A width-w block therefore
has at most (b+w)!/b! recurrent states. At b=0 these are permutation
inversion-code coordinates. A supplied compressed periodic head input
can now be evaluated on this box, including surplus blocks outside the
earlier Catalan suffix domain. A 10^100-step idle run needs 443 summaries
and four leaf sweeps in the one-cell control. Nine tests, all 27,131
small arbitrary-mass states, and complete silent boxes through width
nine verify the implementation. The actual canonical boundary program
is still missing; the factorial box does not improve the canonical
Catalan state bound. The subsequent [delay-cell theorem](../../delay-cell-families.md)
disproves the tentative silent-mass capacity floor(w^2/4): a width-thirteen
silent nine-cycle stores 43 units. An exact local rule shifts a periodic
boundary signal by one tick per inserted cell. Together with a verified
receiver, it gives silent nine-cycles of every width w>=10 and mass
7w-48, with direct arbitrary-time coordinates. The complete constructed
cycles cannot contain a canonical root: their mass exceeds their head's
maximum. The known three-cell color also excludes every leading delay
pattern, even for a finite canonical interval. An internal application
would need a different prefix supplying the signal. Eight tests and an
independent scalar audit pass.

The [unit-increment period criterion](../../unit-increment-period-obstruction.md)
connects another proposed encoding to classical nonlinear Perron-Frobenius
theory. Any recurrent map on a finite k-coordinate box with unit
increments has every period dividing lcm(1,...,k), independently of the
coordinate bounds. A fixed nonlinear readout reproducing canonical root
visits therefore requires k at least the largest prime power dividing
p_n. At n=35 this is 201661. The finite-box proof allows transients and
persistent auxiliary state; seven tests and 2,303 exhaustive small-map
controls pass. This constrains recurrent replay encodings, while the
one-shot least-fixed-point route used by ARRIVAL remains open.

The [erodible cap-four classification](../../capped-erodible-four.md) is another
completed structural detour: across all widths there are exactly 28
nonempty cycles and 715 states whose entire ordinary orbit stays capped
by four and erodes to empty. Maximum width twenty and maximum period 53
are both sharp. A finite prefix-contact certificate exhausts at depth
25, with an independent edge and component verifier; the supplied
complete catalogue supports exact long-time queries. This does not
bound general cap-four cycles or transient capped canonical intervals.

The [sharp capped-window bounds](../../capped-window-bounds.md) address those
canonical intervals using the stronger I_16 promise. At every width
n>=17, caps three, four, eight and sixteen permit at most 5, 11, 29 and
466 consecutive states respectively. All sixteen cap bounds are attained
at width seventeen. At least p_n/467 states have an occupancy above
sixteen in the first sixteen cells, so explicitly processing those events
and compressing only the low-cap gaps gives at most a constant-factor
reduction in source steps. Parameterized high-occupancy jumps remain open.

The [quiet-boundary theorem](../../quiet-boundary-locality.md) supplies a different
exact transformation: on a fixed background with zero head, cumulative
input bounded above by d can affect at most the first 2d cells, provided
the separating zero exists (guaranteed at width at least 2d+2). Zero-net
pulses returning to such fixed states have at most binomial(d,floor(d/2))
memory states. Budget two admits exactly one possible nontrivial action,
the three-cell toggle 001 <-> 010. Supplied compressed inputs retain exact
endpoints, clocks and counts on a Catalan-sized local state space. Six
focused tests and 266,164 independent factorization/word controls pass;
a roughly 10^200-sweep supplied calculation uses twelve local sweeps.
This is a driven-block detour: the barrier prevents propagation through
an arbitrarily long fixed background, and no canonical input constructor
has been obtained.

The [oscillator-chain follow-up](../../oscillator-chain-returns.md) moves to
period-three backgrounds. Two suffix-isolating identities give exact
phase rewrites `0w -> 1w` in 23 sweeps and `10w -> 01w` in 297 sweeps.
Their certificates imply the rules for arbitrary chain length. Complete
phase maps through seven blocks form a verified finite binary-tree
automorphism, but the apparent doubling pattern fails at the seventh:
two 32-state phase cycles have physical periods 535,463 and 910,564.
The remaining `11w` returns contain more than 99 percent of those clocks.
Five tests and independent replay certify these finite results; a recursive
clock transformation and canonical coverage both remain missing.

A separate [tree-contraction theorem](../../gate-contraction-sign.md) computes
the sign of the full sweep without orbit traversal:
`det(A_n)=(-1)^((n-1) C_(n-1))`. It is negative exactly at powers of two
greater than one. Positive cycles of a local gate correspond to
contracting a vertex and its first child, which also gives a closed
aggregate local cycle inventory. The terminal-signed sweep has determinant
one at every width n>=2. Five tests and exhaustive checks on 290,511
Catalan states validate the implementation. These are global parity
identities; they do not identify the canonical period.

The [payload record-maxima theorem](../../payload-record-maxima.md) classifies
every finite physical payload map: only one interval of initial payload
positions can merge, and its endpoint is the maximum piston position
visited. Constant-size summaries retain endpoints and exact terminal
counts under concatenation and powering. Above any supplied base cycle,
the theorem gives all physical cycles, transient counts, settling depths
and power ranks. Five tests and independent graphs on 23,712 physical
states verify the implementation. The base history remains an input.

The [sweep-surgery follow-up](../../payload-sweep-surgery.md) factors the
physical sweep as an idempotent retraction after the ordinary sweep.
Its changed arrows are indexed by C_(N-2), giving an exact weighted
section for A_N that includes the canonical root at every N>=3.
A constant-size partial-injection summary locates the first changed
arrow in a supplied compressed height history. Six tests, all 2,055
small section returns and canonical checks through width 24 pass.
Explicit shared smaller cycles recover exactly the earlier complete
cycle catalogue: width 24 still constructs 79,609 smaller states for
a 942-step canonical orbit. That construction route is closed; useful
continuation requires compressed histories or partial returns without
materializing those smaller cycles.

The [ordinary-extension classification](../../ordinary-payload-extensions.md)
now exhausts the cycles that avoid those changed arrows. For a varying
rightmost position, an active compatible lift exists exactly when every
run at the maximum has even length. Iteration is a cyclic binary-word
rule: the sole persistent case has maximum indicator 110110..., while
all other active chains stop after at most two steps. Including isolated
extensions, a chain can increase its primitive period by at most a factor of two.
Closed descendant counting formulas use powers of 1+z+2z^2; persistent
families have one additional geometric-series factor. Seven tests and
independent graphs on 82,498 larger states verify the classification.
These compatible families are a completed structural detour. Computing
the canonical period still requires handling the changed arrows.

The [canonical root-extension theorem](../../canonical-root-extension.md) now
handles exactly one changed source. Its necessary-and-sufficient test
uses terminal-one run parities. When it passes, the next period is
`(1+(v_n mod 2))*p_n+1`, and the entire next terminal word is a leading
zero followed by cumulative parity of one or two copies of the old word.
This connects the extension to binary discrete integration. In particular,
two terminal visits at an even width determine both following widths:
the triples 8--10 and 16--18 have periods 30,31,32 and 466,467,468, with
constant pulse counts 23 and 451 respectively. A supplied g-node history
program transforms in O(g) integer work, without larger sweeps. Seven
tests, 2,721 abstract height walks and all canonical orbits through width
forty verify the implementation. The follow-up below exhausts the actual
successful source widths as 2,3,4,5,8,9,16,17; the longest chain has four
extensions. Further recursion must handle additional changed arrows.

The [unimodal-kernel theorem](../../unimodal-return-kernels.md) proves that a
single terminal run at width R+1 certifies an exact first return after
removing R cells, for every suffix. This explains all six old arithmetic
families through one independent-prefix and descending-pile argument,
including exact terminal counts for a one-cell residual. A finite
repeated-block certificate then proves that the only kernels at any
width are R=1,2,3,4,8,16. Thus there is no larger kernel of this type.
The resulting small-residual calculation gives p_19=936 and v_19=364
with two returns and 32 smaller gates after kernel certification, despite
175 exceptional sources in that larger orbit. Ten tests, 1,590 exact
source-return checks and 48 complete canonical counters pass. The same
certificate gives the first terminal return from the all-one state at
every width: its clock is one of 1,2,6,16,436, determined by the width
modulo sixteen, with an explicit repeated-block endpoint. The general
counting objective remains open; a further reduction must handle the
pile reversing direction after it starts to descend.

The [all-one erasure detour](../../all-one-erasure-plateaus.md) proves that
`H(O_n)=H(O_(32 floor(n/32)))` for every n>=32. After exactly 475
erasure steps, every width in a block of 32 reaches the same explicit
state `X B^(h-1)`, with |X|=24 and |B|=32. A finite unary cascade
certificate proves the identity at all widths; its construction costs
60,296 binary transitions and 64 stored configurations. The endpoint
also gives an exact stopped-sweep transformation at canonical all-one
entrances. Seven new tests and an independent audit of 645 endpoints
pass. These infinite families of equal erasure times strengthen the
old plateau observations, but do not compute the unknown canonical
periods. A later scale must include the moving boundary, as the next
result demonstrates.

The [erasure-front follow-up](../../erasure-front-counterexample.md) refutes
the stronger dyadic-band conjecture: H(O_128)=H(O_223)=439773, while
H(O_224)>=20000172. The jump at 224 is the first failure of the proposed
dyadic rule. An exact marker law computes all balanced-prefix erasures
from one shared trajectory and certifies the complete preceding table.
A new all-width bound gives T_n>=H(O_n), and p_n>=H(O_n)+n-1 except at
n=2,4. Thus the verified survivor also proves p_224>=20000395.
Six new tests and separate literal boundary checks pass. The large run
retains its full cost; it provides lower bounds, not an exact period or
an asymptotic speedup. The 32-cell all-width plateau theorem survives.

The [erasure marginal clock](../../erasure-marginal-clock.md) gives a new exact
period readout. Assign a terminal-one state u||1 the nonnegative weight
H(u||1)-H(u), and every other state weight zero. On every erodible
ordinary cycle these weights sum to the primitive period. A directly
constructed canonical state contributes H(R_n), so the remaining weights
give the exact excess over that lower bound. At width 50, just three
positive weights, 70,968, 366,482 and 2,372, sum to p_50=439,822,
despite 71,672 terminal-one visits. Seven tests and a charged audit of 117
erodible cycles and 41 canonical controls pass. The residuals reproduce
two earlier hard erasure jobs, including one at the original width.
Finding the positive successors and their skipped terminal-visit parity
cheaply remains open; the diagnostic constructor still traverses the lap.

The [completion-cycle theorem](../../erasure-completion-counter.md) now avoids
that support chart. Put B(x)=A^H(x)x and begin at a=B(R_n). A cyclic
erasure marker synchronizes whenever the ordinary state reaches the
root, proving that B has a unique canonical cycle and that its lap from
a has elapsed time exactly p_n. Its terminal counts give v_n. There
are at most min(k_n,floor(p_n/n)) cycle queries, where k_n counts positive
marginals. Width 35 needs 30 completion steps rather than 32 positive
events; widths 50 and 69 each need three. Six new tests and a charged
audit of 117 erodible cycles and 42 canonical controls pass. The literal
constructor has constant state storage but still takes p_n+H(R_n)
sweeps. The next missing operation is a faster completion query with
its full ordinary endpoint, clock, and terminal parity retained.

The [deletion-code assembly identity](../../completion-from-deletion-code.md)
reduces that endpoint operation to smaller ordinary powers. Each erased
prefix cell joins a growing closed suffix; the deletion times specify
its n arrivals. Between arrivals, the suffix evolves at width below n.
Paid cycle discovery then reconstructs the full endpoint and terminal
count. A 366,482-sweep width-50 completion needs 1,932 assembly sweeps
once its code is supplied, but code extraction still takes all 366,482
erasure sweeps. Six new tests and a charged audit of 2,444 erodible inputs
and 42 complete canonical counters pass. The valid-code assembly bound
is 2^n poly(n), still exponential and excluding code construction.
For parity, certified gap residues modulo twice the adaptive suffix
periods suffice, together with the final erasure clock. Constructing that
information without replaying long waits is the remaining target.

The [paired-erasure theorem](../../paired-erasure-clocks.md) settles the first
residue bit on every erodible even-sector state: deletions occur in
adjacent pairs, d_j is congruent to j+x_0 modulo two, and H(x) has the
head's parity. After phase normalization, G^2 is exactly A^2 followed
by deletion of a terminal (2,0) when present. This closes erasure and
the completion assembler inside the known Fuss–Catalan subsystem. It
also proves H(O_n) odd and H(R_n) congruent to n modulo two at all widths.
Six new tests and an audit of all 3,544 sector states through width
twelve, including 716 erodible states, pass. The paired times and their
higher residues remain uncomputed by this phase rule; the literal
paired extractor still pays for the waiting time.
The same closure sharpens the conditional assembly bound on this domain
to (27/4)^(n/4) poly(n), approximately 1.612^n poly(n), including paid
suffix-cycle discovery. This remains exponential and excludes code
construction and the number of queries in a complete counter.

The [completion-rotation theorem](../../completion-rotation.md) connects the
completion map to monotone circle dynamics. On any erodible ordinary
orbit, all completion cycles have the same coprime step count q and
winding w. Their number r satisfies r*w<=b_*, where b_* is the minimum
number of nonempty balanced prefixes along that orbit. A prime state
(no proper balanced prefix) forces one completion cycle winding once,
extending the exact period readout beyond canonical orbits. The new
prime-source counter verifies the saved foreign width-42 and width-48
jobs with eleven and five completion steps. All clocks and prime searches
remain literal paid work. The complete-domain audit checks 475 erodible
cycles through width twelve, including a winding-three example.

The [native delay-line identity](../../native-delay-line.md) gives exact long
transport inside the even sector. An arbitrarily long cap-five clock
carries any binary pattern of two-unit deficits left by one positive
site every six sweeps, until the first reaches its driver. Endpoints
and clocks have direct formulas, and terminal visits are zero. Six
tests and an independent audit of 66,573 patterns verify the identity;
a 4,010-cell control replaces 20,036,982 replay gates by direct endpoint
construction. Three following deficit bits determine the first overflow
4, 6, 8, or 9 sweeps after arrival; a finite local certificate proves
this for every length. The complete first-exit endpoint therefore costs
linear work too. The fixed prefix excludes canonical membership, and
subsequent larger-occupancy dynamics remain unresolved.

The [first native reflection](../../native-reflection.md) now follows a single
deficit through one complete outward-and-returning excursion. For every
k>=24 divisible by six, a moving front changes the bulk clock, scatters
at the receiver, and returns excesses two and four to the driver. A phase
cancellation gives an exact 6k clock and a constant-size formula for the
entire endpoint, with zero terminal visits. Five tests, an all-amplitude
affine packet certificate, and 45 independent complete excursions pass.
A 4,810-cell control replaces 34,624,800 replay gates by direct endpoint
construction. The output has new boundary words; their subsequent
interaction is still needed for a closed period computation. This remains
a noncanonical family.

A [bounded continuation](../../native-reflection.md#6-bounded-continuation-the-three-clock-words-do-not-persist)
shows that the three simple aligned clock words disappear from the original
delay interval in the tested 490-cell run. This does not exclude a broader
compressed description. It motivates the user's suggested algebraic detour.

The [local-density theorem](../../local-density-conservation.md) now classifies
every uniform additive nearest-neighbor conserved density, allowing
arbitrary nonlinear pair dependence and any abelian coefficient group:
its spatial sum is just a multiple of total mass. A quantitative version
bounds separation of equal-mass words by fourteen times their mass times
the maximum conservation defect on an explicit polynomial probe set.
For longer windows, compact silent cycles explain four exact finite-mass
charges. These cannot extend to all-width conservation laws; a single
extra unit already breaks their zero extensions. Exact rank certificates
over F_2, Q and R classify the corresponding cutoffs and rule out repairs
on the next mass when conservation is required on all finite words. Seven tests and an
[independent audit](../../results/local-density-conservation.json) verify the
results. This gives a concrete cross-mass validation test for invariant
discovery, without ruling out other filters or producing a period bound.

The [all-range follow-up](../../all-range-local-conservation.md) now proves the
exact classification for every finite support and every abelian coefficient
group. A normalized density loses its last-coordinate dependence after
at most r-1 prefix transfers: each transfer inserts a leading zero into
the relevant tail. Repeating this leaves only total mass. Thus increasing
the window size cannot produce a new uniform additive conservation law.
An adaptive constructor turns any supplied non-mass normalized window into
a genuine Catalan violation with polynomially many density queries; a
10^100+25-cell witness remains compressed. Eight tests and an independent
audit verify 9,006 formal identities and 911 constructed violations.
This closes the uniform additive-local-invariant route, including modular
charges. Boundary-dependent, width-dependent, nonlocal, and canonical-only
observables remain outside the theorem, as does the canonical counter itself.

The [local-autonomy theorem](../../local-autonomy.md) strengthens this from
conserved quantities to exact dynamical summaries. A uniform additive
finite-range summary admitting Q(Ax)=F_n(Q(x)) on every Catalan domain is
still just mass, even if F_n is nonlinear and chosen separately for each
width. A separate sharp result concerns complete zero-padded window profiles
at a single width: r<=n-2 has explicit conflicting successors, while
r>=n-1 reconstructs the entire state. Thus an explicit autonomous table
of complete profiles cannot reduce the Catalan state count. Six tests,
9,006 independent formal identities, 1,176 collision checks, and 164,997
profile reconstructions pass. Additional history, boundary information,
width-dependent feature definitions, and canonical-only constructions
remain outside these results.

The first [conditional peak contraction](../../even-peak-contraction.md) replaces
the even-width canonical dynamics by a parity-controlled full or stopped
sweep on one fewer coordinate. It has an explicit domain, a clock of one
or two, and a local parity observable. The canonical cycle becomes its
unique odd cycle. A signed determinant ratio consequently cancels every
foreign cycle and encodes p_n-1 and epsilon_n; succinct evaluation of that
ratio remains open. Direct iteration still takes p_n-1 steps, and the
transformation does not yet close recursively or handle odd widths.

The bounded alternative of constructing complete lower ECO cycles is
closed as a lead: at even widths such a catalogue already needs at least
p_n-1 states. At width 24 it expands 941 projected states into 79,609 lower
states, versus canonical period 942. No larger catalogue search is planned.
The new conditional rule, physical controls through width 50, independent
determinant checks, and 25 related tests are committed.

The [modular determinant follow-up](../../modular-determinant-readout.md)
clarifies the algebraic route. A two-phase root contraction gives the
same cancellation for every finite permutation, so it is equivalent to
the root resolvent rather than evidence of special Snaperz integrability.
It also covers odd physical widths. Values and first derivatives at a
random point of an explicit finite ring recover the period and terminal
parity with O(n^2)-bit elements and expected constant many determinant
pairs. Huge common Taylor-zero multiplicities do not increase this
precision. Twenty tests and supplied large-factor controls verify the
arithmetic. A subexponential evaluator for the implicit determinants is
still missing; further readout refinement is not the main next task.

The [controlled peak follow-up](../../controlled-peak-recursion.md) closes the
one-step recursion with an integer fibre. Full and stopped sweeps have
the same projection after deleting the rightmost peak; the lower control
is stopped exactly at the top fibre. Ordered-particle coordinates express
this feedback using a three-valued velocity carrier and expose a sharp
one-particle-per-step bound on influence toward smaller mass labels.
Both formulas pass 47,424 nontrivial lifted-step checks, and controlled
compositions preserve endpoint, duration and terminal parity. This is
still a one-step representation, with no long-time work reduction.
Stopped sweeps already have a three-cycle at width five, excluding the
proposed convergence shortcut. Close that bounded attempt: another
coordinate refinement or literal orbit benchmark is not the next target.

The next [quiet-suffix experiment](../../quiet-suffix-excursions.md) implements
an actual temporal transformation: reuse a safe prefix excursion while
advancing independently cycling suffix blocks by modular phase lookup.
With an explicitly supplied cut, two canonical width-30 states with
swapped quiet blocks reuse the same 33-sweep prefix summary. The complete
counter's default chooser misses that cut, but makes a 1,443-sweep jump
and saves about 29% of gate evaluations at that width, including its
catalogue and auxiliary prefix work; this is not a total-runtime claim.
At width 50 it skips only ten sweeps. More decisively, if B prefix sweeps
construct the cache and Q outer iterations finish the count, then
p_n<=(B+1)Q. Hence B+Q>=2sqrt(p_n)-1. This literal-prefix constructor is
closed as a primary lead, irrespective of catalogue tuning. A useful
continuation must construct long excursions without reading their
interior prefix states. Fifteen tests, complete controls through width
50, and independent largest-jump replays support the implementation.

The [unbalanced-cut test](../../inert-cut-clocks.md) closes a proposed escape:
two isolated factors cannot delay their first interaction through a
coincidence of cycle phases. The right head stays zero or positive,
so the clock is the left factor's first terminal value at least two
or one. The same literal-prefix work barrier applies. On the actual
width-42 source, every cut with at most forty left cells allows at most
244 independent sweeps; the 41|1 cut retains the original long clock.
Its balanced queue cascade has already moved all mass into its final
queue by sweep 260. Five tests and a
[charged audit](../../results/inert-cut-clocks.json) verify these statements.
No nonliteral waiting-time constructor or complete faster counter follows.

The [gate-history retiming test](../../gate-history-retiming.md) considers an
order-dependent change of coordinates before choosing an independent cut.
Each gate receives exactly its old input/output sequence shifted by an
explicit integer h_i<=i. An all-order optimizer consequently needs only
integer delay cases. On SOURCE_42, every fixed order and cut using at most
forty left cells has first interaction by time 260, versus 245 before
rescheduling. The optimizer uses 245 forward and 39 inverse source sweeps;
it does not traverse or receive the 71,209-sweep terminal wait.
Six tests and a [charged audit](../../results/gate-history-retiming.json) verify
the coordinate formula, full gate histories and maximizing witness.
The terminal trace has a known global shift, giving an endpoint correction
on open blocks and unchanged visit counts on full cycles. This preserves
all required block outputs but supplies no fast interacting-block
constructor. Later changing cuts and adaptive coordinate changes remain
outside this single-cut result.

The [static inventory probe](../../spatial-inventory-bound.md) tests a separate
structural route. Unordered positive-occupancy/zero-run blocks have only
exp(O(n^(2/3))) possible inventories. A subexponential bound on the number
of canonical arrangements per inventory would therefore bound p_n itself;
that bound remains unproved. Twelve complete orbit censuses, including
widths 35, 50 and 69, find small fibres, but the ambient alphabet is much
larger than those orbits. This does not establish a compression theorem.
Six tests and an [exact audit](../../results/spatial-inventory-bound.json) check
the inventory formula and finite results. No larger census is proposed:
continuation requires a canonical block-order lemma or an actual long-block
constructor, rather than another fitted pattern.

The [inner-power experiment](../../return-terminal-cocycle.md) tests a different
place to split: intermediate states inside the arithmetic return map can
have shielded prefixes even when the physical input is erodible. A cold
catalogue through width eight completes the hard width-42 first-event
query at time 71,209, but saves only 11,448 gates, about 0.62%, after
construction and eliminates no forward sweep evaluations. Close this
bounded shortcut; expanding its catalogue is not the next step.

The retained result is an exact integer terminal observable for every
certified arithmetic family with at least two residual cells. An explicit
tail-shift potential corrects individual excursions and telescopes over
a full cycle, removing midpoint replay from this evaluator. Six tests,
315 independent physical excursion checks, and complete counters through
width 50 support the [charged audit](../../results/return-terminal-cocycle.json).
The outer return loop and its literal inner work remain; no recursive
closure or subexponential counting bound follows.

The [rational-readout theorem](../../rational-readout-obstruction.md) rules out
another proposed shortcut: a small rational linear update with an
arbitrarily complicated rational decoder. If it reports exact recurring
root visits, its dimension is at least q-1 for every prime q dividing
p_n. Neither unlimited decoder degree, division, nor a nonperiodic latent
orbit escapes this bound. Widths 35 and 50 respectively require at least
201,660 and 219,910 rational linear coordinates. The prime bound is sharp;
explicit scaled cyclotomic controls attain it with quadratic division.
Every admitted period also divides an explicit envelope of size 2^O(D).
This excludes fixed dimension across all widths, and shows D=o(n) would
already imply a subexponential physical period. It does not exclude all
subexponential-size models or prove exponential period growth. Nineteen
related tests and five independently replayed canonical controls support
the audit. Close this linearization attempt; nonlinear updates and an
implicit determinant constructor remain outside the theorem.

The [stopped-sweep embedding](../../stopped-sweep-embedding.md) shows that
constant stopped controls are not automatically a simpler base case.
Fixed quiet buffers embed every ordinary n-cell trajectory into stopped
dynamics with only seven or eight extra cells, preserving endpoints,
time, and an explicitly located terminal observable. The two stopped
periods are lcm(4,p_n) and lcm(11,p_n); their gcd recovers p_n, and the
odd buffer preserves the needed inner parity. The constructor costs
O(n), with only 15 constant buffer-verification sweeps. This is a
reduction, not a general time lower bound. The padded states are outside
the larger canonical orbit and its stopped root basin. Further stopped
work needs a proved entrance restriction or a method that accelerates
ordinary dynamics too. Fifteen related tests, 103,755 whole-domain phase
checks, and charged complete-cycle controls through width 35 verify it.

The [root-basin follow-up](../../stopped-root-basin.md) gives the exact
convergent restriction: P_N^t(u||R_(N-|u|)) equals
G^t(u)||R_(N-|G^t(u)|), where G is ordinary terminal erasure.
It reaches the root exactly when u erodes, with the same elapsed time.
Every canonical terminal-one entrance is in this class. At width 69 a
verified canonical entrance has first stopped event 254,160 and reaches
the root at 323,103. Even a finite-time final-bit oracle on this root
basin would compute an erodible first-event clock with O(n) queries and
O(n)-bit horizons. No fast oracle is supplied: literal stopped evaluation
uses exactly the erasure work plus one boundary gate per tick. Fifteen
tests and 20,754 local identities support the reduction. This closes
convergence alone as a proposed simplification; a nonliteral clock
constructor is still required, and convergence from every canonical
phase is not claimed.

The [monomial-model theorem](../../monomial-readout-obstruction.md) extends the
algebraic representation bound to nonlinear updates made of products,
quotients, and fixed integer powers. Initial coordinates and constants
may be arbitrary nonzero reals, and the rational decoder has no degree
bound. Positive models still need d>=q-1 for every prime q dividing p_n.
Signs can carry an extra binary clock, giving the weaker but necessary
d>=ord_q(2) for odd primes; an explicit seven-cycle in three coordinates
shows why that distinction is essential. Even signed models at width 35
need at least 201,660 coordinates. All admitted periods satisfy
p_n<=2^(7d+4), so d=o(n) already forces subexponential direct simulation.
This does not settle all subexponential-dimensional models or finite-time
clock queries. Twenty-six related tests, exact sharp controls, and an
[audit](../../results/monomial-readout-obstruction.json) reusing previously paid
canonical periods support the result. Close this pure monomial attempt;
updates involving addition and finite-time clock constructions remain open.

The [settling theorem](../../algebraic-settling-obstruction.md) tests a uniform
algebraic evaluator for the finite-time stopped clock. An algebraic
automorphism with a fixed rational readout cannot reproduce a delayed
permanent change, regardless of dimension or degree. A monomial model
on d nonzero real coordinates permits such a change only by time d;
exact rank-stabilization indices over Q and F_2 give a sharper bound.
The saved width-69 run therefore needs at least 254,160 coordinates for
its terminal bit, or 323,103 for its full endpoint, in that monomial
interface. Nilpotent shift controls attain the dimension bound. These
claims require one model correct at every time: a finite-horizon
interpolating polynomial and an irreversible quadratic update explicitly
escape them. Twenty-one related tests and a
[hashed audit](../../results/algebraic-settling-obstruction.json) verify the
controls and application to previously paid stopped clocks. No new
Snaperz count or fast finite-time evaluator follows. Close this uniform
algebraic-model branch; separate-horizon constructions and irreversible
or conditional iteration remain open and still need a cost advantage.

The [polynomial-recurrence readout](../../recurrence-clock-certificates.md)
extracts every finite step clock compatible with a supplied recurrence
in polynomial time in its dense encoding and the horizon's bit length.
It checks integer roots and transition equations without scanning the
wait, and reports ambiguous or inconsistent certificates. This closes
the readout problem, not the construction problem: a degree-one relation
can simply contain an already known clock in its coefficient. The only
input-derived control here is the previously known short root cone.
For recurring root markers, polynomial coefficients cannot reduce the
homogeneous recurrence order below p_n; sparse binary-encoded shifts
have a different cost model. Eight tests and a
[hashed audit](../../results/recurrence-clock-certificates.json) verify the
readout and keep supplied hard clocks separate from input-derived ones.
No new hard count or long-time reduction follows. Further work must
construct the defining coefficients without first computing the clock;
more fitted recurrences or readout refinements alone are insufficient.

The [exchange-map reduction](../../exchange-sweep-embedding.md) checks a possible
base operation for further return-map elimination. Fixed Catalan prefixes
of three and six cells embed A^2 and A^3 into E=F_(0,0). The lcm of their
exchange periods is p_n; the odd-stride internal terminal parity gives
epsilon_n. Both inputs are constructed in O(n), without an orbit table.
Thus a general exchange counter would already solve the requested count.
These embedded inputs are outside E's own canonical root orbit, so a
solver restricted to that orbit remains outside the reduction. Literal
evaluation of the two inputs takes at least 2p_n injection sweeps.
Five tests and a [hashed audit](../../results/exchange-sweep-embedding.json)
verify the endpoints, complete internal traces, and readout. This closes
using E as an assumed easy power primitive; it supplies no acceleration.

The [powered-oracle limitation](../../powered-oracle-counting.md) separates fast
stepping from generic period discovery. Cleve's classical order-finding
lower bound survives exact root-orbit membership and sound false-positive
filters. A polynomial-cost relabelling also preserves the actual short
forward/backward Snaperz root cones on a Catalan universe. Thus a generic
counter needs exp(Omega(n)) queries even when arbitrary powers are granted
at unit cost with subexponential-bit exponents. This is an oracle-family
theorem, not a lower bound for the fixed Snaperz rule or its actual p_n.
A first-hit flag, a useful factorized period multiple, or a specifically
Snaperz aggregation identity supplies information beyond that interface.
Five tests and a [hashed audit](../../results/powered-oracle-counting.json)
verify the conjugacy and coupling calculations without treating supplied
large oracle periods as Snaperz discoveries.

The [local-gate group theorem](../../gate-group-obstruction.md) gives an
unconditional exponential dimension bound for shared linear models of
the actual Snaperz gates. At prime width p>=5 those gates generate at
least Alt(C_p). An elementary permutation-module argument then forces
D>=|C_p|-1 over every field, even with nonlinear features and nonlinear
decoders. Restricting to a prime tail gives exp(Omega(n)) at every width
when either the root test or terminal-one bit is retained. Affine updates
inherit the bound. Six tests and a [hashed audit](../../results/gate-group-obstruction.json)
check the gate words, isolated prime cycles, primitivity, and field
identities. The requirement is arbitrary local schedules; a representation
only of the prescribed full sweep, or nonlinear return arithmetic, remains
outside this theorem. No growth assumption on p_n is used.

The [two-sweep strengthening](../../sweep-tail-group.md) requires only the
ordinary sweep A and the tail sweep P that omits the first gate. Their
joint action is transitive and primitive at every width. A small-support
first-gate power and the classical minimum-degree bound imply that this
pair generates at least Alt(C_n) at every sufficiently large width.
Thus any nonconstant shared linear encoding already needs c_n-1
coordinates over every field; affine encodings need c_n-2. The audit
certifies the full Catalan bound at widths 50 and 69 without period
inputs. Five new tests and a [hashed audit](../../results/sweep-tail-group.json)
check the fibre identities, composite block witnesses, and support bounds.
This closes the shared linear A/P contract; it does not cover A alone,
one fixed return schedule, nonlinear updates, or canonical-only algorithms.
Do not extend this branch merely to classify exceptional small widths.

The [finite polynomial-group extension](../../finite-polynomial-group-obstruction.md)
allows arbitrary polynomial degree and arbitrary decoders over number
fields, while requiring the two ambient updates to generate a finite
group. Abboud's odd-prime polynomial-group theorem then forces explicit
rational dimension at least (2/3)c_n-O(log c_n). This is an unconditional
exponential representation bound, with no assumption on p_n. Finiteness
is essential: an explicit reversible polynomial lift uses only 2n
coordinates and O(n^2)-size circuits to implement both sweeps and their
inverses. Its derivative proves infinite ambient order even though every
encoded trajectory is finite. Seven tests and a
[hashed audit](../../results/finite-polynomial-group.json) check the integer
bounds, 8,220 encoded updates, global inverse controls, and exact
derivatives. The lift gives no fast powering or counting algorithm;
it is a constructive scope control for the finite-group obstruction.

The [global-power follow-up](../../polynomial-power-obstruction.md) then tests
whether the compact lift can actually skip time. Its exact ambient
t-step map and terminal queries require Omega(t log n) arithmetic gates,
including circuits with division. An invariant plane gives an explicit
second-order polynomial recurrence whose highest-degree terms cannot
cancel. More generally, every two-register scalar polynomial lift of
a non-involutive finite real permutation requires at least t+1 gates
for its global t-step map, regardless of the interpolants. Charged
birational coordinate changes retain this obstruction. Seven tests and
a [hashed audit](../../results/polynomial-power-obstruction.json) also verify
the limits: involutions can have cheap global powers, and finite-domain
queries can be easy despite ambient degree growth. Implicit quotient
aggregation remains open; global powering of this lift is closed as
a counting lead.

The [common-reversal theorem](../../common-reversal-obstruction.md) tests a
different bridge to the known negative-exponent size reduction. At every
width n>=4, no bijection of Catalan states simultaneously reverses the
full and tail sweeps, or the first two local gates. The proof uses the
unique longest first-gate cycle and two explicit tail steps; it has no
representation-size or canonical-period assumption. It also excludes
uniform negation of both return-family parameters with arbitrary fixed
transformations before and after the program. Six tests and a
[hashed audit](../../results/common-reversal-obstruction.json) check exhaustive
small-domain searches, physical parity corrections, and the boundary
cases. One-map and parameter-dependent reversals remain possible;
this attempt gives no reduced canonical computation.

The [implicit algebraic-model theorem](../../algebraic-matrix-core-obstruction.md)
closes another shared-model escape. Even if a huge tensor or projective
feature space is controlled by small complex matrices, a nonconstant
full-domain model of both A and P requires base matrix degree at least
c_n-1 whenever the alternating-containment hypothesis holds and c_n>=74.
The generated matrix group may be infinite. The proof combines finite
component lifting with the finite linear-group Jordan bound; six tests
and a [hashed audit](../../results/algebraic-matrix-core.json) check arithmetic,
sharp projective controls, and implicit symmetric powers. This is a
matrix-degree bound, not a general counting lower bound. Close this
shared algebraic representation branch; canonical-only transformations
and nonalgebraic return rules remain outside it.

The [free-group word test](../../free-word-period-obstruction.md) considers a
nonalgebraic alternative: fixed reversible substitutions on words or
conjugacy classes, with arbitrary compression and decoding. Periodic
conjugacy dynamics factors through homology modulo three. Even on the
canonical orbit alone, this requires rank at least 109,955 at width 50
and 470 at width 69. A shared full-domain A/P model has exponential rank
for all sufficiently large widths, without a canonical-period growth
assumption. Seven tests and a
[hashed audit](../../results/free-word-period-obstruction.json) check matrix
orders, word models, marker encodings, and independently counted periods.
This closes the fixed-automorphism attempt; context-dependent word
programs and nonperiodic latent models remain open. No faster return
constructor is supplied.

The [endomorphism follow-up](../../word-endomorphism-periods.md) closes the
noninvertible-substitution exception for actual words. The subgroup
fixed by alpha^p has rank at most the alphabet size; alpha acts on it
with order p, giving a faithful integral matrix of that order. The
canonical rank bounds become 219,910 at width 50 and 3,538 at width 69,
even with arbitrary decoding and a finite latent transient. A shared
nonconstant full-domain A/P word model requires rank at least C_n-1
under the existing group certificate and large-degree threshold.
The cyclotomic period envelope was already proved for linear models;
this extends its scope to fixed word substitutions. Six tests and a
[hashed audit](../../results/word-endomorphism-periods.json) check erasing
models, arithmetic, and reused period certificates. No interaction rule
or accelerated return constructor is obtained. Close this variant too;
guarded, state-dependent transformations remain a separate question.

The [fixed-hierarchy test](../../hierarchical-clock-models.md) addresses a
nonlinear tree model: encoded paths whose prefixes update autonomously.
A shared nonconstant A/P model on all C_n must have C_n children at its
first informative split, at every n>=2. Arbitrary depth and noninjective
tree endomorphisms do not help; the proof uses existing primitivity.
For a canonical-only cycle, only the largest-prime-factor branching bound
follows. Both bounds are sharp in their stated representation models.
Six tests and an [audit](../../results/hierarchical-clock-models.json) cover
all 16,384 binary depth-three endomorphisms, sharp odometers, and a
five-branch A-only model that fails for P at width four. Changing prefix
depths or using arithmetic on a large radix escapes the hypothesis.
No lower bound on general tree algorithms or canonical counting follows.

The next [tree-cancellation test](../../split-return-product.md) identifies
K=A^-1 F as a return map of two independent ordinary sweeps, where F is
the leading-one return. First-prime splitting preserves the endpoint,
clock, and a specified product terminal observable; an lcm computes the
complete weighted return. At R_35||R_50 it summarizes a 21.18-billion-step
K cycle using 641,483 fully charged source sweeps. This is a genuine
split-input reduction, not a canonical width-85 count. At R_n the first
factor is the original n-cell canonical cycle, so the same constructor
still takes p_n sweeps. Five tests and a [hashed audit](../../results/split-return-product.json)
verify the rule and that limitation. Direct tree cancellation is closed
as a canonical shortcut; intervening A operations in F=A K couple the
pieces and cannot simply be commuted away.

The [coupling audit](../../split-return-coupling.md) identifies a complete
failure of direct transfer, beyond the root alone. Every canonical
leading-one return alternates between head-one and second-zero states,
so its first prime factor changes at every step. No power of the fixed
first-prime product return can perform such a step. Combining two steps
recovers exactly P^3 A E with clock head+4, the existing two-zero
arithmetic reduction. Independent physical checks also transport terminal
parity with the necessary endpoint correction. The product proposal has
returned to the prior unresolved family, rather than closing recursively;
close this direct transfer attempt instead of extending its benchmarks.

The score/filter results below describe the preceding research direction.
They are retained as proved tools and limitations, rather than the current
primary construction target.

The [invariant-score counter](../../invariant-score-counting.md) now gives a
fully quadratic synthesis route. Require an exactly invariant score s
with s(R)=1, but allow non-Boolean values and an approximate clock h.
If the off-root squared clock residual J is below one, the sums of s^2
and x_last*s^2 overestimate the two true counts by less than one.
Flooring recovers both counts. For supplied rational linear score and
clock feature families, two exact normal-equation solves find a passing
pair or exclude the whole family for this certificate. Compilation,
synthesis, and re-verification are implemented and polynomial in the
total feature encoding. A uniformly feasible family of subexponential
encoding size remains missing.

The [weighted-return extension](../../weighted-return-scores.md) contracts
these certificates directly onto a section. For duration t, the clock
residual is H(Fy)-H(y)-t*s(y), and its squared loss is divided by t.
This equals the minimum physical loss over all intermediate clocks.
Dyadic divisors preserve soundness within a factor of two and control
rational denominators. In the sixteen-zero section, every physical
cycle lasts at least 467, allowing the robust clock budget 4203/16;
Booleanity and invariance budgets remain global and unchanged.
An exact finite-table solver and 31 focused tests verify this route.
Simple coordinate features pass at physical widths 17--20 but fail
the exact-invariant certificate at 21 and 22. Compact feature construction
and weighted return-correlation aggregation remain open.

The [uniform invertible-score theorem](../../uniform-invertible-score-obstruction.md)
now restricts one natural global architecture. Fixed invertible letter
matrices with any fixed polynomial readout cannot give a nonconstant
score conserved across all sufficiently large Catalan widths. No spectral
or conjugacy-invariant readout assumption is needed. For finite groups,
any fixed real decoder with even subexponential total invariance loss
is forced to be exactly invariant and therefore width-only: a single
nonzero error can be copied onto 2^t distinct states at widths n_0+D t.
This includes fixed collections of permutation-automaton features.
Singular automata and promised-domain invariance remain candidates.
All 28,224 GL(3,F_2) matrix pairs have
replayable arbitrary-readout certificates; 35 related tests pass.

The [fixed-width follow-up](../../fixed-width-reversible-obstruction.md) removes
the common-decoder restriction for finite groups. At every sufficiently
large individual width, small total invariance loss forces every decoder
to be nearly constant. More directly, any sound Boolean filter using a
bounded reversible finite-state architecture retains exponentially many
false positives. Thus a fixed finite cascade of these filters followed
by survivor enumeration cannot count in exp(o(n)) time, even with models
refitted at each width. Symbolic survivor counting and larger growing
or singular architectures remain open. Replayable residue certificates,
fixed-width error replication, and 45 focused tests accompany the proof.

The [balanced-block repair theorem](../../balanced-block-filter-obstruction.md)
gives a stronger direct bound. Every reversible deterministic automaton
with q=o(sqrt(n)) states that accepts the canonical all-one state also
accepts 4^(n-o(n)) foreign states. No invariance assumption is needed,
and the model may change with n. A finite graph condition extends the
construction to singular automata, including the existing sector filter
after choosing a different shielded prefix and block alphabet. These
same collisions exclude both score-and-clock certificates for scores
depending on those automaton states, even with a separate root marker
and arbitrary clocks. Fifty-three focused tests pass.

The [erodible-domain extension](../../erodible-block-filter-obstruction.md)
replaces shielded prefixes by a bad-sector root composition. At even
widths, q=o(sqrt(n)) reversible filters still retain 2^(n-o(n)) false
positives inside c=chi=eta=0. All free and repair blocks preserve that
promise by the root-append theorem. The sector filter rejects this new
family, leaving a gap for the combined erodible-sector domain.
Independent erasure controls, 9,216 constructed promised false positives,
and 62 focused tests accompany the proof.

The [joint-sector follow-up](../../joint-sector-filter-obstruction.md) closes
that gap for **survivor enumeration**. After erodibility, both colors,
and the sector constraint, any reversible q=o(sqrt(n))-state filter
accepting O_n still retains 2^(n/2-o(n)) states at even widths. Free and
repair blocks are aligned-sector root compositions. The proof counts
survivors; it does not certify that they are foreign, exclude compact
membership, or obstruct symbolic aggregation. A closed-component test
also covers some singular models. The audit checks 10,240 literal
survivors, and 71 related tests pass. Symbolically counting and correcting
survivor sets remains the constructive priority.

The [canonical-anchor extension](../../canonical-anchor-filter-obstruction.md)
also handles **every filter with at most three states**, including singular
ones: accepting O_n and A^(-1)R_n forces 8^(floor((n-4)/8)-2) joint-domain
survivors at every even n>=20. A complete 17,904-case certificate audit
and a proved 48-width lift establish the all-width statement. All 54
previously inconclusive three-state models are covered. For larger models,
the new sufficient graph test can target either anchor and use arbitrary
padding loops. A polynomial recurrence compiles an entire exponential
root-block alphabet without enumeration. Seventy-nine related tests pass;
the result still concerns survivor enumeration, not symbolic counting.

The [root-family transfer](../../root-family-transfer.md) now counts the entire
O_4-prefixed root-composition family accepted by any fixed q-state DFA
using at most q+q^3 transfer states. Its rational series has an exact
finite-support/polynomial/exponential growth decision, with physical
witnesses in the exponential case. This avoids an inconclusive repair
test for that family. It also exposes a limit: a ten-state regular
predicate accepts both canonical anchors but only two canonical states
overall, so anchor acceptance alone cannot force an exponential bound
for arbitrary model size. This predicate has false negatives. The new
counter covers an explicit noninvariant subfamily, not the full canonical
orbit. All 5,898 small models are audited and 87 related tests pass.

The [uniform DFA compiler](../../uniform-dfa-invariants.md) now supplies the
missing soundness test for fixed transition tables, including singular
ones. A finite Dyck grammar computes **all** invariant final-state
readouts, either at every allowed width or after finitely many exceptions.
It gives exact exception cutoffs and the smallest root-normalized Boolean
filter, which therefore accepts the whole canonical cycle at those widths.
It also exports the complete affine scalar score family to the exact
clock solver. No Catalan domain or canonical orbit is enumerated by the
compiler. All 1,492 small architecture/width-condition cases retain
exponential root-family survivors; larger controls recover the sector
invariant and exact finite defects. The score export succeeds at width
four and fails with unary clocks at width six. Ninety-seven related tests
pass. The next learning target is transition structure with a passing
clock certificate, rather than final-state labels inferred from samples.

The [counter-collision theorem](../../sector-counter-collisions.md) rules out a
natural extension of the known sector automaton. At each even n>=8,
a canonical state shares its **entire transition-count vector** with
C_floor(n/4)-C_(floor(n/4)-1)=2^(n/2-O(log n)) provably foreign states.
Arbitrary nonlinear readouts, counter weights and moduli, and a separate
root flag cannot distinguish them. A generic two-loop condition extends
the construction to other base automata and products. The result excludes
exact membership, survivor enumeration, and both score/clock certificates
for this feature interface. The known color chi rejects these witnesses,
so this is not an obstruction inside the full known filtered domain.

A separate [integer-lattice certificate](../../sector-counter-obstruction.md)
classifies the additive invariant counters: every such statistic on the
sector automaton is constant throughout its accepted domain at each even
n>=8, even with width-dependent weights in arbitrary abelian groups.
The two results suggest learning additional state that retains order or
changes future transitions. More counter precision alone cannot help this
architecture. Complete finite certificates, 2,858 literal counter
collisions, and 115 related tests accompany the results.

The [joint-promise collision theorem](../../joint-counter-collisions.md) now
constructs 2^floor(n/16) indistinguishable survivors at every even n>=16
inside c=chi=eta=0 and S_0. They share the canonical phase A^14 O_n's
entire sector-DFA transition histogram, aligned-pair histogram even
within pair-position parity classes, terminal bit, and root flag.
Sound nonlinear readouts retain this exponential family; randomized
cascades restricted to these data have the same acceptance probability
on every member. Fixing o(n) cells in prefix and suffix windows still
leaves 2^(n/16-o(n)) survivors. These are
survivors, not uniformly certified false positives: at width 32, both
block words 00 and 01 are canonical, while 10 and 11 are foreign.
The proof, 1,008 literal member checks, and 126 related tests support
the enumeration bound. Symbolic counting with an exact canonical
correction and richer ordered features remain open.

The [section-prefix theorem](../../section-prefix-recognizer.md) now makes the
known I_16 filter static: seventeen occupancies determine its exact
membership and next-section clock, with no query-time sweeps. A fixed
1,143-state binary DFA recognizes it and supports exact Dyck counting.
The first sixteen cells alone are insufficient. Balanced right extension
preserves both the flag and clock. This is a known outer filter, not a
canonical membership algorithm.

It also settles which half of the preceding collision family is foreign:
I_16 accepts exactly the words whose first bit is zero. At every even
n>=18, the other 2^(floor(n/16)-1) words give certified foreign collisions
inside the core/color/sector promise, excluding both score/clock
certificates for that original feature packet. Adding all known section
filters removes that half but leaves equally many indistinguishable
survivors, all with clock 437. The survivor collision even preserves
every transition count of the sector-times-I_16 product automaton.
The audit verifies 91,764 section-tower states, and 145 related tests pass.

The [local-score obstruction](../../local-score-obstruction.md) narrows that
search. Arbitrary sums of functions of k=o(n) augmented cells cannot
meet either the invariant-score or fully approximate robust certificate,
even with an unrestricted clock and arbitrarily many features. The
witnesses are erodible and have both known prefix colors zero. This
excludes additive local scores, not products of filters or small global
automata. A uniform 21-state sector feature escapes the witness and
provides an orbit-free non-Boolean synthesis control at width four;
it still accepts foreign cycles at larger widths. Sixty focused tests
pass. The next target is a uniformly cheap family of global, countable
features, with coefficients synthesized exactly.

The [robust score-and-clock certificate](../../robust-root-isolation.md) now
allows fixed positive global error budgets. A nearly Boolean score s
with small sweep-invariance error, root acceptance, and a separate
approximate clock h identifies the canonical cycle exactly. Cubic
readouts recover both counts within 7/32, so rounding gives the full
physical pulse count. These are total errors over every Catalan state,
not average or sampled errors. Their exact evaluation costs polynomial
work in the supplied weighted-automaton encodings.

For linear feature families, every clock coefficient can be eliminated
exactly before searching for the score. With q score coefficients and
total feature encoding S, the remaining problem has four polynomial
inequalities of degree at most four. A theoretical real-feasibility
algorithm therefore gives cost 2^O(q) poly(n,S). Uniformly constructed
families with q=o(n), S=exp(o(n)), and a feasible certificate would
suffice. The compiler, exact clock elimination, and rational verifier
are implemented; the general multivariate feasibility solver is not.

Forty-three focused tests pass. A width-four control certifies the count
using a unary clock family containing no exact clock for the supplied
score. That score still pays for its canonical orbit. A separate,
label-free calculation excludes the complete known-color score family
with unary clocks at width four. The next target is a uniformly cheap
score feature family, with clock fitting performed exactly. No such
family has been established. The older pair-potential loss floor does
not automatically exclude this two-model certificate. The later
[canonical window](../../clock-window.md) excludes pair clocks at three
residues modulo sixteen. [Independent heights](../../clock-locality.md)
give a linear lower bound on clock interaction order at even widths.

The preceding [amplified-potential construction](../../amplified-potential-counting.md)
turns a supplied compact membership score into exact counts. A
d-state potential with loss E<=c/C_n for fixed c<1 has a certified
score gap. An explicit degree-O(n) polynomial sharpens that score,
and symmetric powers aggregate it using binom(5d+2+K,K) multisets
instead of ordered tensor states. The total work is subexponential
when d=o(n) and the supplied encoding size is subexponential. A cheap
uniform constructor for such a canonical model is still missing.

The [earlier direct-rounding criterion](../../approximate-potential-counting.md)
requires the stronger loss E<3/(C_n(C_n^2-1)), but has polynomial cost
in the model size. Both routes are implemented. Amplification recovers
the counts in two positive-loss controls that fail direct rounding;
these controls still pay for their source orbits. The augmented-pair
loss floor at widths 16q,16q+1,16q+2 remains too large for both of these
one-potential routes. This exclusion concerns their normalized-derivative
score and loss E, rather than an independently represented score and
the new off-root clock loss J.

The preceding [algebraic membership construction](../../algebraic-membership-synthesis.md)
provides a constructive route from compact static models to the exact
count. Four tensor moments and a sweep-transducer correlation compile
exact all-state Booleanity and invariance equations. A second static
automaton for a clock potential certifies that the accepted set is exactly
the canonical cycle. These equations can be checked without enumerating
cycles, and their integer readouts give both period and terminal parity.

Existential-real synthesis has cost exp(O(D^2 log(n+D))) for indicator
and potential dimensions at most D; a bound D=o(sqrt(n/log n)) would
therefore settle the counting objective. Such a bound is unproved. The
implemented compiler verifies exact rational certificates and emits
polynomial constraints; it does not include a general feasibility solver.
Known-color controls are solved symbolically through width 100, and
paid canonical-trie controls check the root-isolation mechanism. Fourteen
focused tests pass. The model-size construction, not loss evaluation or
count readout, is now the outstanding obligation in this route.

The [new triple-filter obstruction](../../sparse-triple-obstruction.md) holds at
every width 16q: one foreign state passes every sound static test of
three positions, even when each position includes both occupancy and
prefix mass. It also passes the known root-color restrictions.
Randomly chaining those triple tests cannot remove this shared blind spot.
The witness is nonerodible and misses I_16 above width sixteen.

The [erodible fixed-period transfer](../../erodible-short-cycles.md) tests a
possible repair of that witness construction. It counts erodible states
and surviving-core sizes directly in the spatial model. Finite graph
certificates give complete all-width polynomials for periods 1 through
14, ruling out unbounded-width erodible families at those periods.
There is no all-period bounded-width theorem or canonical counting bound.

The [new contact theorem](../../periodic-contact-transfer.md) does give a uniform
embedding: erodibility is equivalent to every prefix surplus attaining
zero on the cycle. At any supplied period this removes the unbounded
spatial height counter, making the erodible width series rational. A finite
graph decides bounded width versus an infinite repeated-block family.
The period parameter remains exponential; no all-period acyclicity or
subexponential canonical counting bound follows. Completed audits cover
periods 1--20,23,24, with 21 and 22 explicitly capped.

There is now a [uniform obstruction and a symbolic escape](../../contact-profile-obstruction.md).
The full forward contact graph needs exponentially many explicit profiles
already in its first row. But the period-470 prescribed-prefix problem
admits exact family pruning: a terminal-forcing pattern rejects all mixed
choices among 2^73-1 local histories, leaving one completion. Its graph
now has four states and unique total width twenty. The rule is proved for
the whole independent-choice motif family. A small representation covering
arbitrary canonical histories is still missing.

The [fixed-lookahead theorem](../../fixed-lookahead-obstruction.md) now shows
that every fixed number of jointly checked spatial columns still leaves
exponentially many explicit profiles. A stronger rooted construction at
candidate period 2p_n has a unique root visit and primitive temporal
period, yet passes the fixed-depth checks. At width fifty, sixteen-column
lookahead admits a proved family of 2^236 such false positives. These are
partial strips, not full trajectories. The result excludes a general
size guarantee from bounded lookahead; symbolic families, growing depth,
global suffix constraints, and direct scalar algorithms remain open.

There is now a [general symbolic suffix counter](../../symbolic-suffix-counting.md).
A compressed boundary-word family acts on C_(w+1) suffix states when w
physical cells remain. Concatenation, independent choices, all contact
conditions, and terminal parity can be counted in exp(O(w)) times a
polynomial in the supplied circuit size. A proved final-count bound
allows modular evaluation without enormous intermediate integers. The
generic engine rejects 2^(10^100) stitched prefix choices using fourteen
suffix states. Constructing the needed canonical circuits with w=o(n)
remains open.

The [stopped-prefix reduction](../../root-return-circuits.md) now removes the
separate period-query gap. Stop each prefix path at its first root return
and pad to horizon C_n. A single suffix contraction, retaining the number
of real steps and terminal parity, recovers p_n and the complete pulse
count. An automatic finite constructor verifies the interface, but its
explicit prefix automaton and circuit can grow exponentially. A small
uniform automaton cannot improve the asymptotic class of simulation by
the existing transfer-rank bound. The remaining target is a proved small
circuit constructor for the single horizon C_n, with every intermediate
construction cost charged.

The [support-annotation obstruction](../../annotated-circuit-obstruction.md)
also constrains circuits for that single horizon. If every real terminal
records the prefix support mask, a suffix-state product extracts a grammar
for the complete canonical mask lap. Support-history separation forces
p_n <= (2n-5)(g_cat C_(w+1)^2+1). Thus small annotated circuits with w=o(n)
cannot improve the subexponential classification of literal simulation.
Boundary-only circuits with a symbolic validity proof remain open.
Separate coordinate grammars also escape this theorem, but their joint
mask word can require exponentially more grammar rules; efficient local
compatibility checking needs its own argument.

The [separate-coordinate verifier](../../coordinate-lap-certificates.md) now
supplies that compatibility argument with one-sided probabilistic error.
Additional compressed branch and nonnegative slack histories turn every
sweep rule into a linear identity. Finite-field fingerprints check all
time positions in polynomial time in the total supplied grammar size,
without building joint masks. A detected mismatch can be localized to an
exact integer counterexample. The audit rejects a 35,357,590-frame false
lap with only two defective transitions using 20,940 grammar nodes.
An explicit family at widths divisible by four has O(n^2)-node false
certificates of length Theta(C_n), also with two defects. Polynomial-time
fingerprint checks avoid the Omega(C_n) uniform samples needed for constant
rejection probability.
The construction of small true coordinate **and auxiliary** grammars is
still open. This is a verifier with controllable false-positive error,
not an established exact or subexponential canonical counter.

The [flow grammar obstruction](../../flow-grammar-obstruction.md) now rules out
a generic polynomial-size auxiliary compiler. Short grammars for all
coordinates, their swept outputs, and their pre-gate occupancies can force
one flow grammar to have exponentially many rules. At width 132, the
supplied grammars have 2,916 nodes while that flow needs at least 2^64
concatenations. The rows are individual Catalan states, not a canonical
trajectory; construction under the canonical promise remains open.

The [exact modular pulse filter](../../modular-pulse-filters.md) avoids this
particular blowup by retaining arithmetic expressions. Intersections of k
single-residue modular tests are counted using CRT and subset inversion
in 2^k polynomial work, with exact violation counts and witnesses. The
engine checks the obstruction's whole arithmetic word without producing
its flow grammar. A local modular decision-program representation with
k=o(n), and a subexponential constructor, would suffice for deterministic
canonical counting. Those representation and construction bounds remain
unproved. The complete decision-program checker is now implemented: it
validates the closing sweep, primitive period, and terminal parity, with
exact accepted counts. The reference audit agrees at widths 1--12,16,20;
its source construction still pays a complete lap.

The [interval-clock bound](../../interval-clock-obstruction.md) further narrows
the construction target. If a description has q time cut points and a
common modular period L, any primitive lap has p_n<=(q+1)L. Interval-only
programs need p_n-1 cuts. A subexponential common period, including clocks
bounded by o(n), cannot improve the asymptotic classification of direct
simulation with subexponential description size. Large common periods
were left open by that bound. A polynomial-time version finds
repeated-state witnesses before full gate verification.

The [sparse-pulse mass theorem](../../sparse-pulse-mass-obstruction.md) now
covers arbitrarily large clocks as well. With q time cuts and at most k
single-residue pulses per coordinate per interval,
log p_n <= log(q+1)+O(log n+sqrt(n k log(2+n/k))). Thus q=exp(o(n)) and
k=o(n) already imply a subexponential canonical period. Large sparse
clocks cannot bypass a long lap in this representation. An existence
proof for such descriptions would now suffice for subexponential literal
counting, without an efficient description constructor; that existence
result remains missing. Dense modular predicates and weighted return
descriptions are outside the theorem. An exact mass-capacity filter and
positive/negative audits accompany the proof; 75 related tests pass.

The [dense-clock obstruction](../../dense-clock-obstruction.md) now covers a
different escape: a few shared clocks decoded through dense interval
tests, even with arbitrary real speeds. Put H=2n-4 for n>=3. If clock j
has e_j decoding boundaries, a contiguous chart has at most
H-1+product_j max(1,2He_j) distinct canonical states. Short support
histories separate states, while a low-dimensional rotation has too few
such histories. The argument concerns a single lap and allows an arbitrary
decoder of the interval-test bits. It also extends to affine coordinate
formulas with multiple floors and shared slopes. Polynomially many
boundaries/offsets and o(n/log n) clock directions, in subexponentially
many charts, would already force a subexponential period. Arbitrary
bit extraction can hide exponentially many boundaries and remains outside
the theorem. Six new tests and a charged audit accompany the result;
30 related tests pass. No canonical construction theorem has been found.

The [rotor readout result](../../rotor-readout-obstruction.md) supplies both a
matching component construction and a stronger interface limit for the
ARRIVAL route. One fixed O(B)-switch graph implements the isolated positive
pair gate at every mass through B, using a common clock and static mass
label. Its arithmetic decoder is external. Reporting an unchanged bit
through exit ports for H calls instead requires at least H switches;
reset/forward reports at masses two and three also force linear growth.
The bound permits nonunique encodings and persistent scratch. Affine token
encodings with complementary reservoirs need Omega(Q) switches to produce
Q copies of a nonlinear gate output. These results leave genuinely
scheduled shared-occupancy encodings open. The amplification bound also
holds for full-sweep compilers restricted to canonical phases, using
three explicit states at every width. An exhaustive 15,890-graph audit
and nine focused tests accompany the construction and proofs; 407 related
tests pass. No complete Snaperz-to-ARRIVAL reduction is supplied.

The [recurrent counting theorem](../../recurrent-rotor-counting.md) gives a
stronger readout route under an indefinite simulation promise. Supplied
internal root and terminal-one observables have rational mean rates
rho and sigma, computable by linear algebra; then p_n=1/rho and
v_n=sigma/rho. Telescoping potential corrections to the observables are
allowed. A uniformly constructed exp(o(n))-size reusable marked graph
would suffice, with polynomial readout cost and no ARRIVAL oracle.
The construction remains missing. A companion obstruction shows that
affine occupancy-charge registers with autonomous clock period M require
p_n to divide lcm(n,M). Independent binary clocks cannot meet this
interface uniformly, irrespective of size. An exhaustive small-graph
traffic audit, paid canonical controls, and eight focused tests support
the implementations; all 415 related tests pass.

The [prefix-aware pair-charge theorem](../../pair-charge-clock-obstruction.md)
now covers arbitrary nonlinear functions of one or two cells, each
augmented with its prefix mass or Dyck height. On widths 16q,16q+1,16q+2,
such data charge with autonomous clock period M requires
p_n | lcm(4,M). A fourteen-state integer trade proves the result over
every abelian group, without limiting encoding size. The same trade
excludes real counting potentials of this additive pair form. Higher-order
features escape the proof, but a paid third-order fit at width sixteen
can memorize all 466 source states. It then passes 436 initial sweeps
at every width 16q, q>=2, before failing on sweep 437. This uniform
counterexample calls for validation across block interactions, beyond
changing width inside a protected repeated-block prefix. Six focused
tests and all 161 related tests pass; no fast constructor is supplied.

The bounded [tree-memory attempt](../../tree-charge-obstruction.md) closes
another concrete rotor encoding. Arbitrary functions of a node's degree,
prefix mass, parent and subtree endpoint jointly, summed over nodes,
still force p_n | lcm(4,M) with autonomous clocks. The same holds for
joint bit/height/matching-partner descriptors of the Dyck word. These
coordinates preserve the full tree, but their additive charge cannot
supply the required phase. An integer certificate and rightmost-leaf
grafting prove this at every width 16q,16q+1,16q+2. Nonlinear tree depth
and general joint data/control encodings remain outside the theorem.
Six tests, independent geometry parsers, and literal lift controls through
width 130 verify the implementation without computing another period.
Close this encoding attempt; no rotor construction or fast counter follows.

The [streaming rotor theorem](../../streaming-rotor-obstruction.md) limits a
different repair: stateless query modules with data-dependent internal
routing. Equal aggregate token injections force identical final memory
and edge traffic. Thus dual-rail AND cannot be reused correctly on every
two-query stream, even with signed internal readout and telescoping
corrections. Prefix-aware pair codes give four-query counterexamples using
only canonical states. For a weaker code separating two macroscopic cell
groups, two actual consecutive canonical histories also conflict.
Time-dependent affine codes for H independent Boolean queries need H bits
of aggregate-input distinguishability; under a 2^N token budget they need
Omega(sqrt(H)) switches. An exact timestamp control pays that input bit
cost. These are universal-query restrictions; a closed canonical simulator
with joint retained state remains open. All 201 related tests pass.

The [recombination certificates](../../scope-recombination.md) constrain every
exact scope layout, rather than a few selected layouts. They prove finite
minimum bag-size lower bounds of eight at n=48 on the full domain and
six at n=32,40,48 inside the erodible suspension. A layout heuristic using
the forced connections still admits false positives. No asymptotic
bag-size lower bound or sufficient layout construction follows.

The [sparse-scope constructor](../../sparse-scope-filters.md) permits richer
distant-coordinate constraints. Given tree bags covering the scopes and
the physical path, it constructs and counts the least invariant root
domain in poly(n,M,L) exp(O(k log(1+n/k))) bit operations, for maximum
bag size k. Prefix masses update by local inverse fluxes. A uniformly
constructible canonical representation with k=o(n) would suffice;
that structural promise is unproved. The finite audit also shows that
the length-69 long-window witness is rejected by four raw coordinates
or three augmented coordinates, while every augmented pair accepts it.

The [mass-sensitive bound](../../mass-bounded-filter-complexity.md) improves
the sufficient representation parameters to **o(n)**. Static window
construction costs poly(n) exp(O(w log(1+n/w))); temporal tree construction
has the analogous bound for k=min(n,b+h+1). Total mass limits the possible
interface words, and the implementation now prunes impossible contexts.
The [exact span audit](../../window-hull-spans.md) nevertheless finds minimum
static spans 25 at n=27, 34 at n=40, 45 at n=50, and 65 at n=69.
The bounds at 27, 40, and 69 survive the combined erodible and
sixteen-zero suspension promise.
These finite checks do not prove an asymptotic obstruction.

The [temporal tree constructor](../../temporal-tree-filters.md) now retains
joint histories of block masses and boundary words. Its total bit cost
is exp(O((b+h+1) log(n+1))), including root-seeded synthesis and both
set counts. The inverse dependence cones make the exponent additive
in boundary span b and horizon h. With the mass refinement, a b+h=o(n) representation
theorem remains missing. One boundary cell and thirteen history steps
still force exponentially many quiet states in the specified aligned
tree class; the witnesses are nonerodible.

The same cone argument simplifies local windows: every invariant domain
defined by joint windows (w,h) is definable by static windows of span
min(n,w+2h). The least static domain is contained in the least joint
domain. At width twelve, the latter has 3576 states for (4,2), while
the span-eight static constructor recovers the canonical 34. The
remaining local-window target is a static span s=o(n).

The new [hierarchical filter constructor](../../hierarchical-mass-filters.md)
counts and closes domains defined by nested block masses and b boundary
cells in exp(O((b+1) log(n+1))) bit operations. Fixed b gives polynomial
cost even for blocks spanning the whole sequence and arbitrarily deep
trees. Local inverse-sweep fluxes provide exact image projections; no
precomputed root orbit or universal exchange table is used.

There is also a new obstruction: at every width 16q, a noncanonical
state passes every sound static test of two adjacent block masses, at
every placement. For trees built from balanced sixteen-cell blocks,
retaining at most five boundary cells forces at least 2^q foreign states
after invariant closure. These witnesses are nonerodible, so the combined
erodibility promise remains open. Nine tests and a separate audit pass;
a b=o(n) representation theorem or richer countable features are
still needed.

The new [section-transition obstruction](../../section-transition-rank.md)
rules out subexponential universal exact linear/read-once tables for
exchange E and the actual return map F=P^31 A^435 E. Every ordering or
binary tree of individual positional-binary bits has an exponential
interface, even with the common input head and step duration supplied.
The proof embeds ordinary power-rank witnesses into exchange and protects
their data through the fixed post-sweeps. It concerns the full Catalan
domain; canonical-only, erodible-only, and filter-specific projections
remain open. Seven tests and a separate finite audit pass.

The new [joint-history constructor](../../joint-history-constructor.md) now
builds and counts invariant domains defined by space-time patches, keeping
correlations between sweep times. It needs only n, spatial span w, and
horizon h, with direct bit cost exp(O(w(h+1) log(n+1))). The newer cone
translation above improves the sufficient representation condition to
w+h=o(n), using the mass-sensitive static constructor. No such representation
bound is proved; completion alone proves only an invariant superset.

At width eight, span three and horizon four isolate all 30 canonical
states, while separate time checks at the same parameters retain 300.
At width twelve, span four and horizon two shrink the completed domain
from 36,244 to 3,576, still above the period 34. Certified period bounds
reject six other parameter choices without traversing those root cycles.
The compiler handles the ordinary sweep. Transferring its bound to
section returns requires a proved restricted-domain or filter-specific
aggregation interface; the universal exact table approach above cannot
provide a subexponential interface in the covered representations.

The newest [survival theorem](../../temporal-filter-survival.md) distinguishes
late rejection from permanent false positives. At every width 16q,
34^q noncanonical states survive every individually sound consecutive-triple
filter at every sweep time. Hence span at most three cannot isolate the
canonical orbit at those widths, regardless of horizon. This exponential
family is nonerodible and fails the sixteen-zero filter; it does not
obstruct their combination. A separate erodible width-fourteen cycle
survives adjacent-pair filters forever.

An exact escape-horizon criterion and finite kernel audit now identify
both kinds of failure. At widths 20 and 24, some erodible states inside
the suspension need over 400 sweeps to violate the tested window filters.
Joint temporal patterns retain more information: a four-value unary
history separates the width-sixteen quiet cycle even though separate
triple tests never do. The next targets are a small static-window span
for ordinary sweeps and a section compiler that constructs
and counts the required filtered domains without a universal exact table.

The latest [weak-filter work](../../lax-filter-cascades.md) follows the user's
proposal to relax conserved invariants into allowed-value tests with false
positives. On the reduced section, supplied pair-value filters checked
before and after one return exactly isolate the canonical set at widths
34 and 40. At width 50, every sampled negative is rejected, yet an
adversarial search finds over 23,000 false positives; sampled accuracy
does not establish a uniform guarantee. The positive tables still cost
complete root laps to obtain.

A new automatic constructor removes that training cost for consecutive
window filters checked at sweep times 0 through h. It builds the least
invariant represented domain from the root alone in
exp(O((h+2)w log(n+1))) bit operations. A representation theorem with
(h+1)w=o(n/log n) would suffice for subexponential counting; it remains
unproved. The same note gives exact cascade probability formulas, a
shared triple-local blind spot, and an orbit-size storage barrier for
explicit random-hash whitelists. Complementary low-diversity features
and short-time rejection bounds are the next constructive targets.

The latest [canonical membership work](../../canonical-membership-counting.md)
proves that two static set counts suffice: the period is the canonical
orbit's size, and the midpoint bit is the parity of its terminal-one
subset. Phase ordering and midpoint reconstruction are unnecessary.
An exact polynomial suspension filter and a smaller section index now
support membership queries, but the latter still needs a root-cycle
traversal to construct. The saved width-50 lookalike survives the filter,
so the remaining membership problem is substantive. The new one-lap
scalar control saves 219911 sweeps at width 50; an efficiently constructed,
countable canonical membership representation remains the target.

The new [window-support constructor](../../window-support-constructor.md)
removes the precomputed-orbit requirement for one representation class.
From n and window span w alone, it constructs the least invariant domain
defined by consecutive-window constraints and containing the root, in
exp(O(w log n)) bit operations. If O_n has such a representation, the
constructed domain is exactly O_n and its two counts give the pulse
answer. With the mass refinement, w=o(n) suffices; no such span bound
is established. Completion alone does not prove root isolation.
The implementation also rejects small spans by exceeding an independent
period upper bound: at width 50 it rules out span three without following
the canonical orbit. Larger capped cases remain inconclusive.

The first [countable membership-learning pilot](../../countable-membership-learning.md)
now tests this direction directly. Occupancy/prefix-threshold trees admit
polynomial exact set counts and sweep-invariance verification, both
implemented and checked. A supervised tree trained against erodible
noncanonical states inside the sixteen-zero suspension fails on held-out
widths and reverses the saved canonical/lookalike pair. Its output changes
on valid sweep edges. The counting machinery verifies the known color
invariant on the full width-50 domain, but no new exact membership rule
emerges. The next candidate needs a new structural hypothesis; increasing
this model's size alone is not supported by the experiment.

The [partition follow-up](../../leaf-partition-obstruction.md) now excludes
repairing that frozen tree by relabeling. For every width at least 65,
all its active leaf regions are connected by certified sweep edges, with
a self-loop. Every invariant or exact autonomous factor through the
leaf ID is therefore constant; invariant closure containing the root
expands to the entire Catalan domain. Two finite spanning certificates
extend to all larger widths by a proved padding identity. Separately,
a width-50 canonical/noncanonical pair shares one leaf while both satisfy
the erodible-suspension promise. New partitions and recursive predicates
remain open; the obstruction does not apply to all threshold trees.

The broader [boundary-window theorem](../../boundary-window-obstruction.md)
now covers arbitrary functions of exact prefix and suffix windows.
With at least three hidden middle cells, every invariant or exact
autonomous factor loses all suffix dependence at prefixes of sufficiently
small surplus. Any invariant set recognized from those windows and
containing the root has at least C_(n-k) states, where k is the observed
prefix length. Enumerating that set is exponential when k=o(n). Comparing
with the certified suspension proves that, for every n>=23, exact
canonical membership cannot use only the first 11 and last n-14 cells.
Separately, at width 50, `1^50` and `1^32 || (3,0,0) || 1^15` have opposite
memberships while both are erodible and in the sixteen-zero suspension.
They agree in 47 of 50 cells. The all-width theorem uses the full Catalan
domain; the filtered collision is a finite independently verified result.
Full ordered recursive predicates and unrestricted counting remain open.

The [recursive-invariant follow-up](../../recursive-invariant-obstruction.md)
now shows that those predicates must retain more than the ordinary orbit
labels of their pieces. At every width, the sweep A and the leading-one
return map E P jointly connect all Catalan states. Consequently an upper
invariant whose leading-one restriction depends only on the smaller
word's A-orbit is constant, even with an arbitrarily large base table.
Any root-containing invariant candidate set with this property is all
C_n. At width 50, `1^32 || 1^18` is canonical while `1^32 || R_18` is not;
the right pieces share one ordinary orbit, and both full states are
erodible and in the sixteen-zero suspension. Relative phase or a
different induced-map type is necessary for useful composition. Root-block
sections alone do not remove the clock: ten visits at width 50 include
one gap of 439763 sweeps out of a 439822-sweep period.

The [shared-factor theorem](../../joint-factor-obstruction.md) also rules out
repairing this by an explicit common phase-state table. Any exact
autonomous factor supporting both A and E P has equal-sized fibres.
An exact root test or return-step clock forces one fibre to be a
singleton, hence all fibres are singletons: the table needs C_n states
at every width. A root-containing domain closed under both maps is
already the entire Catalan domain. Even retaining only canonical parent
membership forces over 1.09e24 common factor values at lower width 49,
from an independently checked section-count divisibility bound. This
does not bound arithmetic description size or general counting time.
Return-specific representations, scheduled conversions, and lossless
arithmetic coordinates with efficient aggregation remain open.

The [potential correction follow-up](../../potential-factor-obstruction.md)
extends the shared-table obstruction to integer root-visit counts
preserved only over complete cycles. Allowing arbitrary telescoping state
potentials still forces C_n states: the canonical unit count cannot wrap
a smaller integer weighted quotient. Rational weights can escape this
argument, with a precise denominator bound. For duration alone, a factor
works up to a potential exactly when it retains each return-cycle mean.
Complete checks through width twelve still force every state at widths
3--12, but that duration-only observation is not an all-width theorem.
Direct static counting and return-specific arithmetic remain open.

The [checkpoint-average follow-up](../../checkpoint-clock-averages.md) derives
exact nonnegative clock defects and proves 5/2 <= mean(c) <= (n+7)/3
for the leading-one return on C_n, n>=2. Upper equality has only 125
states across widths 5--17. Lower equality contains an invariant family
with arbitrary tail dynamics: two returns execute A^5 on the tail.
Identical minimum-mean clock streams can therefore have different full
periods at every n>=13. The physical witnesses are shielded and outside
the canonical orbit; neither the mean bounds nor their classification
provide the missing canonical aggregates.

The [prefix-flow theorem](../../prefix-flow-obstruction.md) now excludes a
natural aggregate alternative: minimizing stationary flow between
observed prefixes. Keeping k leading cells admits a spurious return of
length n+p_(k+1)-(k+1), with every edge witnessed by an erodible Catalan
state. Since p_n>=2n-2, every fixed k fails at all sufficiently large
widths. Even retaining the first n-2 cells fails at infinitely many
widths. At width 50, sixteen-cell flow admits 500 steps instead of the
true 439822. Finite history in an explicit positive-clock shortest-return
graph must distinguish every canonical visit to be exact. Nonlocal
static constraints and implicit arithmetic aggregation remain open.

The [pair-marginal obstruction](../../pair-marginal-obstruction.md) now rules
out a stronger aggregate relaxation using every pair of cells, including
distant ones. At every width 16q, 16q+1, or 16q+2, false occupation weights
supported entirely on canonical states satisfy all pairwise stationarity
equations and give the root weight one. An integer certificate undercounts
by 36; a fractional certificate with strictly positive weights at most
one gives the integer undercount p_n-316. Both preserve terminal parity;
at widths 16q both preserve the exact terminal-one total. An eight-state
cube and a proved block identity supply the infinite-family result.
This also excludes exact additive pairwise phase potentials. Boolean
0/1 occupation constraints, higher-order interactions, and direct
membership-set counting remain outside the theorem.

The [Boolean follow-up](../../boolean-pair-obstruction.md) now rejects 0/1
pair-stationary sets on the full domain: at every width 16q,16q+1,16q+2,
a root-containing set has size p_n-178 while satisfying every unary and
pair balance equation. At widths 16q it retains the exact terminal-one
count. A finite arc exchange and two nonerodible cycles prove the lift
to all q. Separately, 126 distinct erodible states pass the same balance
checks and preserve the correct terminal parity at width fourteen,
where p_14=198. The infinite family fails the erodibility filter; no
infinite erodible family is established by the finite example.
At width 28 the [canonical-only trade](../../canonical-trade.md) keeps
all 78 terminal visits and 5644 of the 7520 states of the true orbit.
Exact higher-order compatibility and countable membership predicates are
still constructive candidates; pair balance alone is not sufficient.

The separately supplied agent report confirms the section-parity identity
with an independent physical-payload proof. Its October 2026 ARRIVAL
reference gives an [updated reduction budget](../../arrival-budget-update.md):
a faithful quadratic-size construction would now suffice for subexponential
counting. No such construction is known. The exact marked-edge readout
already transfers, including the solver's sink-reachability promise.
The [queue obstruction](../../queue-arrival-obstruction.md) rules out direct
nonnegative additive-input, absorbing-count encodings regardless of size.
We strengthen it to total suppression of all departures, and prove that
delaying one input can make two terminating runs finish in reverse order.
Ordinary arrival-time coordinates therefore do not supply monotonicity
either. Static canonical-set counting remains the primary direction;
a scheduled ARRIVAL encoding is a separate, newly less restrictive target.

The preceding [surplus-prefix counter](../../inverse-silence-counting.md#6-exact-extension-to-surplus-prefixes-and-deficient-suffixes)
extends inverse event recursion to unbalanced cuts and both inert boundary
cases, including overflow clocks at `(1,0)`. It computes the saved long
scalar waits and complete period/midpoint counts correctly. The width-50
run reduces gate work substantially, including a certified 56714-step
cache reuse, but remains slower than the scalar counter and stores many
prefix events. The exact clock ledger still excludes an asymptotic gain
from uncached delegation alone. A small suffix catalogue does not bound
the event cache; no subexponential complexity claim follows.

A subsequent [steady-input clock encoding](../../forced-clock-latch.md) makes
the construction issue exact. Append one cell and inject one unit before
each inverse sweep: its eventual value is one plus the original wait.
For erodible inputs, the entire driven system eventually has only its
first coordinate growing. The frozen suffix is an injective deletion-gap
code, but constructing it by traversal still pays for those gaps. The
largest saved wait takes 293548 driven steps to capture 293547. A cheap
constructor for these constants remains open; the eventual straight-line
form alone supplies no counting acceleration or closed-orbit conjugacy.

The preceding [invariant-learning pilot](../notes/returns/return-learning.md#invariant-pilot-complete-cycles-reject-the-learned-conserved-score)
trains on complete erodible cycles with both known colors fixed. Its
learned score still varies substantially within held-out cycles, and
the extracted rule has exact counterexamples. No new conserved quantity
or long-wait shortcut emerged. A separate
[suffix-factor theorem](../../suffix-factor-obstruction.md) proves that every
exact autonomous representation based only on the final n-2 occupancies
is constant on all Catalan states, regardless of nonlinearity or model
size. The canonical-only conclusion holds too; the all-width erodible
joint-color restriction is not established. Keeping the final n-1 cells
is lossless. Conditional updates, additional head information, histories,
and direct scalar counting remain open.

The preceding [bit-layout and tensor-interface theorem](../../bit-layout-rank.md)
rules out subexponential universal exact power and first-event tables in
every ordering and every binary tree of individual positional-binary input
and output bits. It also forces an exponential dense intermediate in
every binary contraction order of an unchanged universal tensor network,
including networks with cycles. The proof uses transported occupancies
2 and 3, which differ in just one bit. Dyadic powers are covered too.
The [paired-cell theorem](../../layout-independent-rank.md) supplies the physical
construction. All witnesses have both root colors, but erodibility is
unproved; their event-output scalar clocks are simply 2k. Different
encodings, conditional or implicit evaluation, and restricted-domain
scalar counting remain open. The network graph itself can be small;
the bound concerns explicit interfaces, not arbitrary evaluation time.

The preceding [histogram theorem](../../histogram-obstruction.md) rules out exact
autonomous embeddings based on unordered occupancies even on the canonical
cycle: their latent period is at most two. Static clock prediction fails
too. Erodible root-block pairs with identical histograms and common
prefixes have inverse waits 1 and m-1, or exact section clocks 9 and 4.
An actual width-50 long-wait input also has an erodible alternative with
the same first thirty cells, histogram, trailing run, and suffix deficit,
but clocks 293552 and 16. The alternative is verified noncanonical.
Ordered features and arithmetic transformations remain open; no fast
counter follows from these information bounds.

The preceding [binary-time theorem](../../binary-time-obstruction.md) addresses
models that read elapsed time in binary rather than advancing one sweep
at a time. Exact finite or linear root-return models need width at least
the odd part of the canonical period, even with position-dependent
transitions and queries restricted to 7p^2. The linear bound holds over
every field; a separate characteristic-zero argument covers head output
when the odd part is prime. Arithmetic programs and single-lap models
remain outside this theorem. A charged single-lap column-diagram audit
finds no useful compression in the larger sampled cases. No growth bound
on canonical periods or subexponential counter follows.

The preceding [support-history theorem](../../support-history.md) proves that,
for n>=3, 2n-4 zero/nonzero masks determine the full Catalan state, with a
polynomial-time decoder that also certifies ambiguity of shorter
histories. Ordinary grammars of the complete mask trajectory therefore
still need p/poly(n) size. Dropping magnitudes does not rescue that
counting format. The three normalized hard states are recoverable from
9,17,17 masks, but their long clocks remain unresolved.

The preceding [scalar congruence theorem](../../scalar-clock-congruence.md) rules
out exact section-clock formulas built from integer constants and +,-,*,
regardless of degree or circuit size, even on erodible inputs with both
root colors zero. Same-parity targets have opposite clock parities at
every width n>=7. Interior waits also defeat every fixed residue
alphabet. Arbitrary rational coefficients, exact division, and piecewise
rules remain open. A separate positive control proves the exact clock
q(R_2||R_2||1^L)=2L+7; it does not resolve the long canonical waits.

The preceding [support-factor theorem](../../support-factor-obstruction.md) rules
out every nonconstant exact autonomous model based only on current
zero/nonzero positions: on erodible states from width three, and even
with both root colors fixed from width five. Encoding and update may be
arbitrarily nonlinear. Every support-only invariant is constant too.
Occupancy values, history, static clock predictors, and canonical-only
models remain outside this obstruction. An independent exhaustive audit
through width twelve verifies the small-width exceptions.

The preceding [whole-cell power theorem](../../physical-power-rank.md) rules out
universal exact small-bond power tables even when each variable is a
complete physical occupancy. A local inverse-sweep rule transports
independent bits across a fixed cell cut, forcing rank exponential in
width. The [first-event extension](../../physical-event-rank.md) gives the same
obstruction with a supplied event time. Both promises include chi=eta=0;
erodibility of these new witnesses is unproved. Their scalar fibre clocks
are simple, so this does not rule out scalar counting or nonlinear models.

The preceding [inverse block counter](../../inverse-silence-counting.md) computes
complete periods and midpoint bits, but its recursive work conserves
elapsed clock: literal sweeps plus reused cached clock equal the period
and midpoint replay. Decomposition alone therefore saves no elapsed-time
work. An exact scalar rule covers 71669 of 71672 section queries at
width 50, while the three exceptions still account for 296356 sweeps.
The saved canonical targets make those exceptions explicit next tests.

The [scalar clock follow-up](../../scalar-fibre-polynomial.md) proves that the
trailing-run rule exactly recognizes the minimum possible clock 2L-2.
It also excludes fixed-degree polynomial and rational clock formulas
on the full Catalan section domain, including the joint-color restriction.
That degree obstruction is not proved on erodible states alone and is
not a counting-time lower bound. The audit saves normalized versions of
the three expensive canonical targets for further exact clock rules.

The preceding [erodible event-rank theorem](../../erodible-event-rank.md) rules out
uniformly small exact spatial linear relations for first-event endpoints
in aligned binary coordinates. At every n>=41, the rank is at least
2^floor((n-27)/14), even when both states are erodible with chi=eta=0
and the exact event time is supplied. Two appended roots preserve the
promise and provide a known clock. This is a representation-size bound,
not a canonical counting-time lower bound.

The preceding [endpoint-fibre reduction](../../event-fiber-counting.md) recovers a
section return clock by counting the states with the same next endpoint.
Relations at widths n and n-1 batch whole terminal runs and supply both
period and midpoint bit. A finite full-domain audit verifies the complete count, but its
constructor is exponential. A separate 56-state relation handles all
first events of time one or two, including the exponential deterministic
table witnesses. The new rank theorem excludes its proposed uniform
small-bond long-event relation in these coordinates. Direct scalar fibre
counts, nonlinear evaluation, and other encodings remain possible.
In fact, all targets in the new hard relation family have the simple
fibre size 2k, despite their exponential relation rank.
Run-iteration work also remains substantial: width 50 has 71672 positive runs.

The preceding [erodible spatial-rank theorem](../../erodible-power-rank.md) closes
the erodible-domain escape for exact matrix-product power tables in the
aligned binary encoding. For
5r+9<=k<=8r+16 and n>=4r+8+k, the powered relation has spatial rank at
least 2^r over every field, even when both input and output must satisfy
c=chi=eta=0. Every cross test lies inside that promise. At dyadic powers
linear in n, the bound is at least 2^(n/20-3). The proof uses the new
identity c(x||R_k)=c(x). This excludes a class of explicit power tables,
not nonlinear evaluation or canonical scalar counting.

The [combined-filter extension](../../filtered-power-rank.md) adds the known
return-section filters, including I_16, on both input and output. It
proves rank at least 2^r for 5r+917<=k<=8r+936 and n>=4r+468+k.
Reverse-erasure ancestry supplies section certificates for every cross
pair, closing the promise gap without assuming section membership is
preserved by appending cells. Any fixed finite collection of these
sections can be imposed at a constant overhead. The audit checks 79
witnesses and 1448 cross-pairs. This concerns exact power tables; scalar
counting, canonical-only restrictions, and different representations
remain open.

The [relaxed power-filter trade-off](../../relaxed-power-filter-tradeoff.md)
allows false positives and randomization. On N=2^r witnesses, real
spatial dimension D and average surviving outputs B obey D B>=N;
the any-field bound is D(2B-1)>=N. Balanced hashes attain the real
bound. Thus a universal explicit filter followed by enumeration of
all its surviving endpoints still requires exponential worst-case
work. Exact symbolic counting and early-stopping verification remain
outside this interface. The audit checks 4165 small sound matrices,
54 further matrices, and exact hash collision probabilities.

The preceding [erodible head-observation certificates](../../head-observation-obstruction.md#8-erodibility-does-not-restore-clock-period-or-midpoint-decoding)
refute a head-only clock or period decoder even on erodible inputs exactly
in the sixteen-zero return section. At width 20, equal infinite histories
in the first sixteen cells and equal erasure horizon coexist with clocks
19 and 1 and periods 936 and 468. A second pair has equal full periods
but different midpoint bits. These exact finite counterexamples also
satisfy both root colors; they do not lie on the canonical root cycle.
They are checks for proposed learned summaries, not a counting-time bound.

The preceding [erodible event-selection theorem](../../erodible-event-obstruction.md)
proves that a deterministic one-way first-deletion endpoint transducer
needs at least `2^floor((n-10)/2)` states at every width n>=12, even with
c=chi=eta=0 and deletion time promised to be one or two. Two fixed
completions select different endpoint heads, forcing the machine to
retain the encoded prefix. This is an explicit-state and streaming-memory
bound. Supplying the clock first permits a constant-size transducer on
these short events; ordinary linear-memory evaluation is also inexpensive.
The separate event-rank theorem covers spatial linear relations even
with a supplied clock. Canonical counting remains open.

The preceding [erodible power-transducer theorem](../../erodible-power-obstruction.md)
closes the erodible-domain escape for deterministic power compilation.
Even with c=chi=eta=0, a universal exact transducer for the largest dyadic
power k<=n requires at least `2^(n/10-3)` states. Reverse erasure constructs
the witnesses with two fixed valid completions; arbitrary output delay
does not avoid the bound. Implicit evaluation and canonical-only rules
remain outside it; the spatial linear extension is proved above. Its original
long-wait first-deletion pairs remain finite certificates, but their
all-width injectivity is no longer needed for the unparameterized
event-selection obstruction above.

The preceding [actual-job audit](../../lazy-deletion-counting.md#5-canonical-origin-does-not-imply-a-canonical-auxiliary-cycle)
finds that two dominant waits in the width-50 count lie on noncanonical
cycles at their own widths. Their waits total 141946 auxiliary sweeps.
A same-width root-cycle rule would miss these inputs; a learning or
symbolic-rule experiment should retain the actual parent/driver context.

The [first-deletion obstruction](../../first-deletion-obstruction.md)
embeds any k-sweep endpoint into a first event at the known time k, with
linear width overhead. A universal first-deletion endpoint transducer
therefore needs exponentially many states, and its spatial linear relation
has exponential rank. The hard inputs can start exactly in the certified
sixteen-zero section. This applies to general Catalan inputs with a finite
first event; erodible-only and canonical-only solvers remain outside it.

The accompanying [terminal-history audit](../../terminal-observation.md) refutes
a stronger erodible-observability conjecture at width twelve. Two disjoint
period-53 cycles have identical infinite terminal histories but different
deletion endpoints and erasure times. Another erodible cycle has state
period 146 and terminal period 73. The stronger
[root-restriction audit](../../root-terminal-observation.md) now finds erodible
aliases with chi=eta=0 at width fourteen, and inside the sixteen-zero
invariant suspension at width 25. An erodible section input at width 27
has full period 468 and terminal period 234. No canonical-cycle aliases
or aliases between simultaneously section-aligned inputs occur in the
audited ranges; neither absence is an all-width theorem. The next counting
target remains a time-and-endpoint rule on the actual long-wait jobs,
with enough state retained to avoid these ambiguities.

The preceding [canonical spectral obstruction](../../canonical-spectral-obstruction.md)
uses only the first step from the canonical root. For fixed unitary dxd
factors, trace conservation at widths 2,...,d^2 forces the factors to
commute, making the entire product independent of the state. Hermitian
factors, including singular ones, need only width two. For general
invertible factors, full spectrum conservation through width
`binom(d,floor(d/2))^2` forces a unipotent commutator; this does not yet
exclude all nonunitary constructions. Exact orthogonal and finite-field
audits include pairs that pass early widths and fail later. These are
invariant-language obstructions, not a counting lower bound.

The preceding [spectral obstruction](../../uniform-spectral-obstruction.md) rules
out informative conserved polynomial class functions of the uniform
product `U^(x_1) V ... U^(x_n) V` for invertible U,V in **every fixed finite
dimension over every field**. Long root prefixes and an invertible
recurrence force invariance under the commutator subgroup, making the
readout constant at each width. The finite-group version covers arbitrary
conjugacy-invariant readouts. This requires fixed factors across widths
and invariance on all Catalan inputs. General nonunitary canonical-only,
width-dependent, singular, and position-dependent constructions remain
outside its scope, subject to the specialized obstructions above.
The independent GL(3,F_2) audit classifies all 28224 ordered pairs.

The preceding [lazy deletion counter](../../lazy-deletion-counting.md) avoids
materializing most unused event coordinates and implements an exact
composition law for driven queues. At width 50 it retains only 114 stream
nodes and 286 stream event coordinates, plus separately charged controls
and cycle histories. It still needs 441312 auxiliary sweeps for period
439822: three long first-deletion waits dominate the work. Splitting
unforced balanced blocks reduces gate work, while splitting every driven
queue creates 533486 nodes. Neither beats scalar runtime on the larger
controls. The next target is a long-time rule for these waits, not more
literal event-stream expansion.

The preceding [deletion-code counter](../../deletion-code-counting.md) supplies an
exact nonlinear coordinate update, a canonical code known without orbit
construction, and a proved arithmetic skip for separated small prefix
cycles. It reproduces complete periods and midpoint bits. At width 50,
prefix macros reduce the outer counter to 32 actions, but constructing
their required codes still takes 439920 auxiliary sweeps and stores
438669 code states. Its auxiliary evaluator motivates the lazy experiment;
the current total cost does not beat scalar counting.

The preceding [eroding-prefix invariant](../../eroding-prefix-invariant.md) keeps
the eventual surviving width when each sweep removes a terminal one.
Balanced-prefix coupling proves that this width is invariant under the
ordinary closed sweep and is zero on every canonical phase. It supplies
new information inside the old joint color domain and on F_(31,435): at
residual width nine the root fiber shrinks from 4862 to 3997 states.
The root's erasure time is a proved period lower bound. Membership still
uses trajectory enumeration, and a constructive exponential family shows
that enumerating the refined domain cannot yield a subexponential counter.

The preceding [binary embedding theorem](../../binary-sweep-transducer.md) gives an
exact four-state sweep, then proves that every deterministic subsequential
transducer for A_n^k on the promised Catalan domain needs at least 2^k
states when n>=7k+2. The witnesses have one fixed width and allow arbitrary
output delay. Thus explicit binary-transducer compilation becomes
exponential already at k=Theta(n), including along repeated squaring.
An implicit k-layer cascade is still small; the theorem excludes its
flattening into a universal transition table, not canonical-only counting
or implicit algebraic evaluation.

The [spatial-rank extension](../../binary-power-rank.md) also excludes exact
linear compression of the universal powered relation. At n>=8k+2,
an identity submatrix of valid Catalan input/output pairs forces bond
dimension at least binomial(k,floor(k/2)) over every field. This covers
position-dependent matrix-product operators and weighted automata;
nonlinear circuits and scalar canonical counting remain outside it.

The preceding [ordered-product theorem](../../ordered-product-invariants.md) extends
the additive obstruction to every group, including noncommuting invertible
matrices of unrestricted dimension. For n>=5, a full ordered product of
prefix-sum edge labels that is exactly conserved by the sweep must be
constant. The same holds on the minimal root-color graph. Replayable word
eliminations prove the finite bases; coprime cycles and cancellation give
the all-length induction. Conserved spectra and conjugacy classes remain
outside this theorem.

The [spectral follow-up](../../spectral-matrix-embeddings.md) rules out informative
uniform 2x2 encodings of the form M(a)=U^a V, while constructing an explicit
12x12 positive control for the known color. An
[exact cubic feature search](../../cubic-boolean-invariants.md) recovers a second
four-cell bit and a 24x24 joint spectral encoding. Their root level set is
exactly the previously known three-coordinate tower restriction; it is
not a new reduction. At widths 7--11 the entire tested cubic feature class
contains only functions of these two bits. The
[return-map cubic audit](../notes/returns/return-cubic-invariants.md) now tests the
already-reduced F_(31,435) map directly. At residual widths 10 and 11 the
entire tested class contains only constants; at widths 8 and 9 its extra
functions merely identify two isolated fixed points. No new useful root
restriction or all-width exhaustion theorem follows.

The preceding [abelian-group theorem](../../modular-invariant-obstruction.md)
established the modular additive case using integer left inverses. Length
4 has a genuine involution exception in both the abelian and group settings.
None of these results is a general counting lower bound.

The preceding [total-clock obstruction](../notes/returns/return-clock-lattice.md) excludes
every straight-line A/P/E program with its natural signed clock for the
five- and seventeen-zero all-input return maps. It allows inverses,
arbitrary powers, shared composition circuits, and arbitrary coordinate
conjugacies. On C_4 every such program has total clock divisible by 14;
literal physical returns give 494 and 15447. This is an obstruction to
the entire weighted language, rather than the existing compiler's
rules or a bounded program search. Input-dependent control, independently
proved clock primitives, and canonical-only restrictions remain open.

The preceding [linear-model obstruction](../../linear-orbit-obstruction.md) applies
directly to the canonical cycle. An exact linear dynamics with a linear
root-marker readout needs p_n features; a fixed-degree polynomial readout
still cannot have subexponential explicit dimension unless direct
simulation is already subexponential. Cyclotomic and binary-order bounds
also constrain models with weaker readout requirements. An exact integer
audit finds full head rank at 40 of 41 tested widths; width 28 has rank
7518 at period 7520, disproving an all-width full-rank guess. These are
representation bounds, not an exponential canonical-period theorem.

The [approximate-clock extension](../../approximate-linear-counting.md) gives
an error-sensitive version: dimension d >= p_n |c|/(|c|+B), where c is
the root amplitude and B bounds accumulated absolute false weight.
Subexponential dimension and relative false weight therefore imply that
literal simulation was already subexponential. Rounded cumulative outputs
escape this result: with p supplied, sparse Fourier sampling gives a
polylogarithmic-dimensional model whose cumulative counts round exactly
with high probability. The coefficient constructor still needs the
unknown period, and terminal parity is not recovered. A numerical
period-2048 control uses 465 coordinates and passes every residue; its
large accumulated absolute error exposes the cancellation used by this
escape. Nine new tests pass, with numerical controls labeled separately
from the exact rank and sampling proofs.

The [monotone rounded-clock theorem](../../monotone-rounded-clock-obstruction.md)
now bounds that escape more precisely. A cumulative root predictor with
error at most 1/4 needs at least p_n/3 linear features if its raw output
is monotone; error below 1/6 forces p_n features. Small dimension instead
requires large total downward variation before rounding. Positive Markov
first-hit clocks face a related concentration bound. A one-state geometric
control can round to a supplied first-hit time only by allowing its margin
to shrink as 1/p. These are representation and fixed-accuracy barriers,
not an exclusion of arbitrary nonlinear models or all exact rounding.
Eight new tests and exact stochastic audits verify the implemented bounds.

The [positive recurrent control](../../positive-rounded-counter.md) now shows
that the shrinking-margin escape can handle every repeated return.
Given p, O(log p) homogeneous Markov reward states produce a nonnegative,
monotone expectation starting at zero that rounds to floor(t/p) at every
integer time. Its margin is at least 1/(4p). Certified dyadic powering
evaluates a query in polynomial bit work in log p+log t, including a
4097-bit time in the audit. The reward rate explicitly contains 1/p;
this is a representation counterexample, not a Snaperz period constructor
or a terminal-parity counter. Seven new tests and 107 exact interval
queries pass. Small state count and rational precision alone cannot
exclude this class once a shrinking margin is allowed.

The preceding [positive-word ceiling](../../boundary-depth-ceiling.md) proves that
the primitive boundary compiler admits at most three successive reductions
of any positive A/P/E word containing an exchange, regardless of length
or exponent size. Its complete residual-table fallback therefore remains
exponential. Signed words escape this ceiling, but iterated lifts can add
arbitrary depth while retaining the original smaller sweep problem.
Learning should propose new interior identities or certified canonical
signed rules, with construction, evaluation, and midpoint costs included.
This is a compiler-class obstruction, not a lower bound on pulse counting.

The preceding [canonical restriction](../../canonical-tower-restriction.md) shows
that the full-domain tower obstruction vanishes on the root cycle.
Only one outer column survives in each parent group, so a compatible
ordering gives a two-piece root action at every width. Constructing that
ordering remains hard: the implemented exact codec traverses a return
cycle, stores Omega(p_n/n) states, and performs p_n-1 lower-dimensional
sweeps. The period and midpoint checks pass, but this is no asymptotic
speedup. Any further interval approach must charge membership and rank
construction, rather than count only the final action's pieces.

The preceding [tower interval theorem](../../tower-interval-obstruction.md) rules
out an entire family of interval representations, even with arbitrary
base ordering and independently optimized phase permutations at two
nested tower levels. Every such order needs Omega(C_n) explicit interval
pieces. Direct affine charts with arbitrary slopes have the same
exponential obstruction, and factoring into more interval isometries does
not reduce the total piece count. This is a full-domain representation
bound; it neither assumes exponential root periods nor proves a lower
bound for the original counting problem.

The preceding [boundary-word induction](../../boundary-word-induction.md) constructs
exact dimension-reducing programs while preserving both state and clock.
It derives the known reductions through four removed coordinates, then
stops at an ordinary sweep power that enters the interior of the sweep
tower. A bounded residual-table implementation counts cycles and recovers
physical midpoints when their respective compilations succeed. A separate
five-instruction embedding shows that even a short boundary program can
contain the original smaller counting problem. The next requirement is
controlled program construction and midpoint access through the tower
interior; short syntax alone does not establish an asymptotic speedup.

The preceding [exact program search](../notes/returns/return-program-search.md) rules out a
larger arithmetic normal form on the canonical orbit: at width 30, one
forward or inverse exchange and three arbitrary integer sweep-power
blocks cannot reach the next reduced return, in any order. A four-block
word does reach it, but its orbit-based discovery costs more than direct
evaluation. A signature learner also rejects about 4.8 billion fixed
parameter choices in one four-block topology on 39 exact canonical
transitions. The remaining target is a recursive program constructor with
an independent physical clock, not a list of fitted endpoint shortcuts.

The preceding [learning experiments](../notes/returns/return-learning.md) test whether suffix
features reveal a simpler return rule after removing the known 16-cell
template. Exact-duration models barely beat a single-step baseline on
held-out widths. A binary return-event model reaches 57.52% accuracy on
fresh widths 73--80, against a 50.72% majority baseline; relative positions
and ordered motif counts perform worse. All labels come from exact
physical simulation, with unfinished returns excluded. No closed learned
state description or counting algorithm follows. The
[ordered-sequence follow-up](../notes/returns/return-learning.md#sequence-pilot-ordered-inputs-did-not-yield-a-usable-mechanism)
reaches 55.67% on 7,851 new observed excursions at widths 81--88, versus
55.78% for a matched tree baseline. Exact subtree perturbations reveal no
reliable explanation of changed return events. This bounded pilot supplies
no new return rule; invariant discovery and transformed coordinates are
the next research targets.

The preceding [correlated-counting result](../../correlated-fibre-counting.md) shows
that a generic nonlinear constraint compiler also needs a structural
restriction. Pairwise exclusions between actual future hold decisions
make a uniform fibre count exactly independent-set counting. Under #ETH,
even bounded occurrence and O(N) factors do not permit a deterministic
subexponential algorithm. The exclusions are externally supplied; this
does not prove hardness of the canonical pulse count. A verified frontier
counter handles the restricted case in 2^O(w) poly(N) bit operations, but
no suitable canonical width bound or long-time composition has been found.

The preceding [compatibility-rank theorem](../../fibre-compatibility-rank.md) rules
out a small separated linear interface between an arbitrary deleted ECO
fibre and a proposed retained history. Its compatibility kernel contains
an identity minor of order 2^r, where r=min(k,m-2) for retained/deleted
widths m,k. Arbitrary basis functions, unlimited scalar precision, and
signed cancellation do not reduce this rank. Bounded-degree polynomial
decoders also satisfy an explicit feature/degree tradeoff.

The witnesses are actual trajectories from the
[fibre-readout construction](../../fibre-readout-obstruction.md), not independently
chosen local completions. Yet their exact compatibility has a compact
product formula, and partially prescribed bits admit direct aggregate
counts. Keeping this nonlinear structure avoids the linear rank bound.
Neither theorem proves a canonical counting lower bound or excludes
general implicit algorithms. The next target remains long-time weighted
composition through resets, with a proved construction-cost bound.

The preceding [mass-prefix theorem](../../mass-prefix-obstruction.md) gives an
unconditional exponential obstruction to an explicit memoryless ECO
interface. Retaining the first m units of mass produces an exact two-choice
successor relation, but its root-reachable closure contains at least
2^(m-2) states after just m-1 abstract steps. Recording the exact head and
time does not eliminate the construction. A balanced decomposition cannot
build this full interface in subexponential time. This does not establish
exponential canonical periods or exclude implicit, history-sensitive
methods; each local edge is realizable, while most combined histories are
spurious for the canonical root.

The preceding [controller bound](../notes/returns/return-controller-bounds.md) allows arbitrary
successor permutations with K controller states. If all modes retain the
same head-plus-constant duration, a prime decrease in consecutive physical
periods forces K at least the larger period. At removed width 34 this is
201,661 states, established using independently replayed canonical counts.
Mode-dependent constants escape that bound, but the natural two-section
extension of F_(31,435) fails on the width-23 canonical lap: identical mode
and reduced head give durations 935 and 467. The next duration rule must
use more suffix information for this section. No subexponential constructor
or exponential canonical period bound follows.

The preceding [canonical period-signature test](../notes/returns/return-period-signatures.md)
constrains any uniform reduction to C_m with duration equal to the head
plus a width-independent constant, even with an arbitrary successor map.
Two adjacent canonical periods already reject every removed width 17--94
in the recorded data; sparse-width checks also reject 95 and the odd
widths 97--133. Counts through physical width 40 were independently replayed.
Testing every arithmetic parameter pair on the surviving small offsets
only recovers the known reductions. This is a finite obstruction and a
cheap rejection test, not an all-width lower bound. The next candidate
must change the duration model, controller state, or domain explicitly.

The latest [head-observation theorem](../../head-observation-obstruction.md)
rules out uniform period decoding from observed prefix histories, even
when those histories are physically valid. Inside F_(31,435), two
certified invariant families have head periods two while arbitrary
suffixes advance by 939 or 941 ordinary sweeps. Their two weighted return
periods recover the original canonical period by a gcd; a phase-corrected
embedding also recovers the physical midpoint bit. Thus the full counting
interface survives even in these constant-observation families. This is
an exact reduction and a uniform-interface obstruction, not a canonical
subexponential algorithm or a general complexity lower bound.

The preceding [reset-word grammar investigation](../../reset-word-construction.md)
proves that constructing a grammar for the physical reset word is
equivalent, up to constant factors, to constructing one for the head
sequence of F_(31,435). The known 112-reset template accounts for much
of the apparent compression: at L=50, 104,832 heights reduce to 936
variable heights, for which the tested grammar uses 361 rules. The audit
still enumerates the orbit. Weighted access is implemented, but canonical
construction and terminal midpoint decoding remain open. Two exact
counterexamples show why the template and a head-only interface do not
supply those missing pieces. See the [next priorities](priorities.md).

The preceding [additive reset-clock attempt](../../reset-clock-sums.md) builds an
exact signed optimizer for supplied prime-power-period words and certified
minima for some twice-prime cases. All 13 certified canonical optima in
the audit still need one clock per reset, including 104,832 clocks at
L=50. Discovery explicitly enumerates the orbit; this is a diagnostic
optimization, not a subexponential counter. Nested or state-dependent
modular programs remain outside the model.

The preceding [modular-clock test](../../modular-clock-obstruction.md) rules out
explicit trajectory charts with one affine floor/mod term per physical
coordinate. Canonical reset alternation limits each chart to L+2 consecutive
states, so a full lap needs at least ceil(p_L/(L+2)) charts. A specified
two-floor extension also fails at L=5. Multiple clocks and nonlinear
decoders remain outside the theorem; no modular counting algorithm follows.

The preceding [temporal-transfer theorem](../../temporal-transfer-obstruction.md)
shows that an exact linear root-return transfer needs dimension at least
p_L, even with nondeterministic paths, signed weights, and finite-field
cancellation. Polynomial duration labels give the bound dW>=p_L. This
rules out cheaply completing the small candidate-history matrix within
that model; binary-encoded long durations and nonlinear methods remain
outside its scope. No general counting lower bound follows.

The preceding [representation theorem](../../sparse-trajectory-obstruction.md) covers
branch-changing sparse rational formulas for orbit coordinates. Any explicit
chart cover of the canonical lap requires support charge at least p_L/(L+1),
even with enormous binary-encoded exponents and free discovery. Such charts
cannot make a long orbit subexponential to represent. Floor/mod, deep
recursion, aggregate counting, and general arithmetic circuits remain outside
the theorem; exponential canonical period growth is not assumed or proved.
See the [current priorities](priorities.md) for the revised scope.

The preceding work focuses on transferring the
modified-family dimension reduction to the canonical dynamics. The latest
[padding obstruction](../../exploratory-leads.md#5-direct-positive-power-padding-is-obstructed)
rules out the direct transfer: for F_(31,435) at reduced width at least 436,
right padding cannot remove even two coordinates while preserving its image.
An exact correction identity identifies the extra evolution a different
embedding or return section would need to handle. A standalone finite audit
supports the proof; no canonical counting speedup follows.

The latest [exploratory batch](../../exploratory-leads.md) tests guarded gates,
gate directions and signed arithmetic parameters. A right-padding identity
gives an actual subexponential weighted counter for a modified family with
inverse sweep powers and mass equal to width. A simple attempted transfer
to the original positive powers fails a small counterexample. An explicit
root-preserving conjugacy also permits arbitrary fixed gate orders, with
midpoint decoding. Finite atlases show that small direction changes often
lengthen the root cycle sharply. None of these results supplies the original
canonical subexponential counter.

The previous [arithmetic induction attempt](../../arithmetic-induction-closure.md)
puts several canonical return maps in the common form F_(d,q)=P_d A^q E
and certifies successive reductions through 16 removed coordinates for
arbitrary suffixes. This is not an indefinitely repeatable reduction.
Its explicit evaluator still executes exactly p_L-1 sweeps per period
when at least three coordinates remain. Two natural next-family
extensions fail exact counterexamples; a large-exponent table variant
pays exponential remaining state space. All 37 new focused tests and
nine independent canonical period/midpoint audits pass. No subexponential
canonical constructor has been obtained.

The previous [deep arithmetic transfer attempt](../../arithmetic-flux-attempt.md)
constructs exact nested summaries and proves an all-width eight-zero
first-return section. Completed canonical counts at L=31,35,50 still need
almost one nested leaf per section return, and a new arbitrary-depth
fixed-guard grammar obstruction explains that failure. A modular variant
changes branches arithmetically but lies outside the canonical Catalan
domain. The eight-zero induced map does not close under the tested next
reductions. All 234 new focused tests pass; no subexponential canonical
constructor has been obtained.

The previous [four parallel relaxations](../../parallel-relaxations.md) produce
exact short-cycle counting at growing width, arithmetic physical responses
to guarded external drives, and two limitations on the tested routes.
For period three, the all-state count has generating function
(1-z^2)/(1-z-3z^4). Cheap prefix abstractions provably leave wide period
bounds, and the current flat affine-repeat template can save only a
polynomial factor near mass=width. All 149 new focused tests pass. None
of these results selects and counts the canonical orbit subexponentially.

The previous [arithmetic return attempt](../../weighted-return-variants.md) tries
three variants: a symbolic large-mass branch, guarded affine repeats, and
residue-class certification. At width 12 and mass M=518q+260, q>=0, it
certifies the primitive period 105672q^2+108744q+27810 and the midpoint
using 480 single returns and four arithmetic repeats. A separate checker
verifies the infinite-family certificate; 98 focused tests pass. This
family contains no canonical M=width instance. All 36 canonical benchmark
cases produce zero guarded-loop jumps, so there is no demonstrated
canonical acceleration or subexponential bound.

The previous [direct counting attempt](../../spacetime-counting.md) implements the
whole pulse counter using parallel gate layers and memoized space–time
blocks. It passes 91 tests, but its cache necessarily uses Omega(p_L/L)
distinct queries; benchmarks also remain close to orbit-sized storage.
This candidate is stopped. No subexponential improvement follows, and
the carrier-front theorems below are not substitutes for the counting goal.

[Round 56](../../round56.md) gives an all-period boundary normal form. In a
specified bulk sector, a three-cell front decreases exactly when its cap
is a root; both known canonical three-cell states avoid that case.
[Exact ancestry](../../boundary_ancestry.md) distinguishes the empty canonical
seed from other coherent histories, including shrinking states with the
same rooted bulk. Proving that every future canonical three-cell boundary
lies in this sector and avoids its root cap remains open. No faster
counting algorithm follows.

[Round 55](../../round55.md) proves that every fixed canonical carrier contact
eventually disappears. A fixed cap contact can persist forever only if
the cap returns to that contact's endpoint size infinitely often. The
[proof](../../contact_episodes.md) also gives an exact two-lap bulk test for
front extinction. Permanent-front positivity remains open; the next
specific target is to exclude decreasing transitions from canonical
states with exactly three transient cells.

[Round 54](../../round54.md) proves the equal-size cap-cancellation conjecture:
if the transient cap keeps its size, its update is exactly the opposite
inverse sweep. More generally every shrinking update is that sweep followed
by rightmost-peak deletions. The [proof](../../cap_cancellation.md) applies to all
admissible ultimately periodic Catalan streams. A separate
[boundary analysis](../../cap_boundary.md) shows why a permanent-front invariant
must account for the actual bulk constraints. The canonical front remains
open; it has been independently reconstructed here through width 250,000.

The [independent-review packet](../../review/README.md) states the exact problem,
compares relevant literature, and supplies selected proofs and a standalone
checker. The user has chosen to keep the research internal; outreach is
not planned. The [archive](../../review/snaperz-review.zip) retains the technical
reference material. The packet does not establish novelty or general hardness.

[Round 53](../../round53.md) recovers the older guarded/lazy-winching analysis
that the initial review packet missed. Four specified ordinary-whirling
encodings fail at length three for every coordinate order and choice of
forward/inverse directions. They share one five-state obstruction. The
remaining recognition question concerns the already-known guarded modification;
this test supplies no new counting algorithm.

`notes.md` preserves the supplied rounds 1–34 ledger. Earlier experiment
files are available in the sibling [simulator submodule](../../../snaperz-extenders/research/README.md).
Statements in the ledger have not all been independently re-proved here.

The supplied [pulse table](../../data/README.md) is saved as a complete first-worksheet
CSV export, with a separate exact-integer extract for the 12 gt counts.

[Round 44](../../round44.md) derives a reflection factorization valid for every
13-cell tail at the length-69 checkpoint, giving q -> 69-q modulo 129.
An exact finite audit selects phase 23 and derives the primitive period
1,125,011. The 834-return map is still explicitly evaluated; this is a
computer-assisted finite proof, not a subexponential counting algorithm.

The [shared-wait calculation](../../canonical69-shared-wait.md) explains the
first `(14,39)^20` excursion pattern. A 27-cell suffix has period 3,430;
the independent 42-cell prefix first interacts after 71,107 sweeps,
allowing exactly twenty complete suffix laps. That prefix is 102 sweeps
after the width-50 lazy counter's saved 42-cell job. The 68,600-sweep
block's endpoint and 64,040 terminal visits are verified exactly. The
smaller wait and canonical entrance are still explicitly constructed;
this closes the proposed two-cell-transfer interpretation without
providing a new asymptotic mechanism. Five tests and a
[hashed audit](../../results/canonical69-shared-wait.json) preserve the cost
accounting and the failed twenty-first normal excursion.

[Round 45](../../round45.md) makes the infinite-family gap precise: the 16-cell
identity holds at every length, but the resulting return map is a different
dynamical system. Direct padding of the length-69 reflection prefix fails
at length 444. A uniform construction of growing checkpoints and their
weighted reflection bridges remains missing.

[Round 46](../../round46.md) proves that a time shift growing with the tail length
repairs the reflection factorization for every length. Gate cancellation
gives a cut identity with no boundary assumptions; a fixed 81-step prefix
certificate yields q -> 82-r-q for the recovered prefix and an r-cell tail.
A separate certificate proves canonical reachability of that prefix after
780 returns for every length n>=64. But the next 834 returns reach the
reflected target only at n=69, for all n>=57: a finite audit and a uniform
prefix obstruction prove this. An extension must change the middle-return
pattern; no subexponential algorithm follows.

[Round 47](../../round47.md) selects a bounded applicability test for an ARRIVAL
switch-network encoding. Exact edge counts reduce to destination decisions
using small binary-counter gadgets, so a sufficiently small faithful
encoding would inherit a known subexponential algorithm. The required
Snaperz occupancy/control gadgets have not been constructed.

[Round 48](../../round48.md) constructs and proves an optimal fixed-mass positive
pair gate using ceil(log2 s) alternating switches, with direct arithmetic
initialization and persistent memory. It also proves that one fixed-entry
reusable gadget supporting every mass up to B needs Omega(B) switches.
This rules out the private logarithmic-size variable-mass components;
globally scheduled or shared-memory encodings remain unresolved.

[Round 49](../../round49.md) identifies a different solver budget: ARRIVAL has
a 2^O(w log^2 N) algorithm at treewidth w, and exact counting preserves
width up to a constant. Polynomial-size encodings with sufficiently small
treewidth could therefore survive the switch-count obstruction. The next
proposed test is a compositional interface for overlapping pair gates;
no faithful Snaperz encoding or width bound has been established.

[Round 50](../../round50.md) tests that interface. Cyclic registers work at
treewidth one, but a separate unique data encoding and gate clock are
provably insufficient even at length three. Both the direct wiring
template and a specified persistent auxiliary-bit extension fail
exhaustive searches. The general small-treewidth encoding remains open;
this experiment supplies no Snaperz counting algorithm.

[Round 51](../../round51.md) proposes carrying the gate schedule in the token's
position, with direct paths between internal control milestones. It records
why the fixed-entry obstruction does not immediately cover this interface,
and why a separate period obstruction still requires canonical-only behavior
or multiple persistent memory encodings. Round 52 carries out its bounded test.

[Round 52](../../round52.md) proves that the path registers plus two gate
milestones cannot implement the length-three canonical execution. A
continuous-walk search also rejects all 9^12 endpoint wirings with one
arbitrary persistent scratch bit at register bound three. Independent
Python replay confirms all 60,546 candidates reaching the fifth gate fail
its reset. These templates are closed; a general token-position encoding
and a subexponential counting algorithm remain unconstructed.

## Python environment

This is a `uv` project. Run:

```sh
uv sync --locked
uv run pytest -q
uv run python symbolic.py 7
uv run python aggregate.py 7
```

If the default uv cache is read-only, prefix commands with
`UV_CACHE_DIR=/tmp/snaperz-uv-cache`.

The experiment uses the pure Python `dd.autoref` backend. An optional
`--backend cudd` accepts a separately installed CUDD binding. BDD substitution
and configuration follow the [upstream dd documentation](https://github.com/tulip-control/dd).

## Early decision diagram experiments

`symbolic.py` builds exact Boolean decision diagrams for the sweep, squares
them, and doubles predicates for whether a marked state occurs in a time
interval. It uses those predicates to locate the first return by binary
descent, then evaluates the midpoint to recover the physical winner bit using
the ledger's midpoint theorem. Construction does not enumerate the canonical
orbit or the Catalan state space. Representation growth and construction time,
including intermediate diagrams, determine whether this is useful.

`aggregate.py` counts the resulting canonical set directly and avoids the last
unused power. `interval_reduction.py` specifies a sufficient interface based
on three exact cardinalities; it does not implement a fast counting oracle.

Read [Round 35](../../round35.md) for the proofs, bounded experiments, and conclusions.
The tested global BDD compiler does not scale: length 9 already exceeds the
20-second budget, and several larger cases exhaust the 1 GiB address-space
limit. This is not an asymptotic lower bound.

[Round 36](../../round36.md) adds integer-offset distance diagrams and a polynomial
certificate checker. Its one-cut width lemma bounds intermediate diagrams
during local verification. The tested canonical diagrams remain approximately
orbit-sized, and their current constructor explicitly simulates the orbit.

Verify a saved example independently of that simulation:

```sh
uv run python distance_certificate.py certificates/round36-L24.json
```

[Round 37](../../round37.md) targets the missing certificate-size claim. It disproves
a same-size modular phase lift with a checked length-14 witness, but does not
settle the all-length subexponential-size question:

```sh
uv run python size_obstruction.py certificates/round37-L14.json
```

`snaperz.py` supplies an independent scalar simulation for validation.

[Round 38](../../round38.md) proves an all-length obstruction to additive invariants
on the minimal Catalan and root-color templates, and implements polynomial
weight synthesis on supplied templates. Finite-memory refinement now builds
verified length-6 and length-8 certificates from the length alone, but the
successful templates have Catalan-scale size; no subexponential bound follows.

```sh
uv run python refinement_experiment.py 8 --memory 5
uv run python distance_certificate.py certificates/round38-L8-synthesized.json
```

[Round 39](../../round39.md) tests selective node splits and coordinate-window
refinement. A fixed shortlist constructs verified certificates from the
length alone through length 14, reducing the length-8 peak from 1,429 to
195 variables. Intermediate size and runtime still grow rapidly; this is
an improvement to the symbolic constructor, not a subexponential bound.

```sh
uv run python window_refinement.py 12 --order shortlist --max-variables 5000
uv run python distance_certificate.py certificates/round39-L14.json
```

[Round 42](../../round42.md) implements exact guarded execution grammars and a
polynomial pulse-count extractor, including midpoint recovery and repeated
returns. A bounded constructor builds verified examples from the length
alone. It also proves an all-length obstruction: `2n-3` sweeps distinguish
any two Catalan states, forcing `Omega(p_n/n^2)` rules in any ordinary word
grammar for a canonical return. Such grammars cannot give subexponential
counting by skipping an exponentially long orbit.

```sh
uv run python execution_constructor.py 20 --certificate /tmp/return20.json
uv run python execution_certificate.py certificates/round42-L20.json
uv run python itinerary_obstruction.py --max-n 8
```

[Round 43](../../round43.md) makes one bounded attempt at a polynomial-factor gain
using indexed guard lookup. The index speeds up the old constructor by
2–3x where both finish, but complete counting is still 88–241x slower than
the new streaming scalar baseline. Different-state reuse spans only 1–4
sweeps on completed cases. The fixed benchmark supplies no evidence of a
polynomial speedup; indexed lookup remains opt-in.

```sh
uv run python execution_constructor.py 24 --lookup indexed --certificate /tmp/return24.json
uv run python benchmark_guard_lookup.py
```
