# Earlier research priorities

> Historical record. For current conclusions and open problems, see
> [the counting results](../../counting-results.md). Run examples from
> [the project directory](../../README.md).

**Current objective: the complete exact pulse count in exp(o(n)) time.**
The user's active goal also permits a proof of impossibility for a broad
class of methods. Representation bounds must state their scope and must
not assume unproved exponential growth of the canonical period.
**Latest user steering:** keep following a promising lead, and allow
detours proving other Snaperz results or finding connections when the
main direction slows. Such theorems are worthwhile research outcomes;
state separately whether they advance the original counting objective.
This supersedes the earlier restriction against local structural work
as a research destination. The front/barrier branch below remains
historical work with no demonstrated counting-time consequence.

**Focus reassessment after the user's prefix-counter question:** these
fixed-width projects were a laboratory for exact weighted reductions.
They have produced real structural tools, but their utility for the main
goal remains conditional. No uniform recursive closure or growing-width
cost bound has been demonstrated; the current large-coordinate threshold
even exceeds canonical suffix mass. The current 102-core-return
certificate is completed and retained; stop expanding widths or cataloguing
nine-cell residue cases as the main research direction. Further work
must first identify a new ingredient that acts on canonical inputs and
can compose with a controlled description size as width grows. The
active subexponential-counting objective is unchanged.

The reason to retain those methods is their exact weighted acceleration:
an unbounded run can sometimes be replaced by one arithmetic transformation
on a return section. The reason to stop extending fixed widths is that
binary mass complexity at fixed dimension does not control complexity
when canonical mass and width both equal n. A renewed prefix project
needs a growing canonical family, exact clocks and parity, and a bound
on the construction and composition costs as width grows.

**Wave detour, with an identification correction:** the
[height-four certificate](../../height-four-wave-cycle.md) rederives an existing
two-packet cycle through eight uniform repeated-block identities. The
[one-sweep bridge](../../wave-packet-identification.md) proves it is precisely
A^-1 PacketState(3k,1,(1,0)); the period and return closure were already
known. Do not count this as a new cycle family. For every k>=2, width
N=3k+2, the source height word (322)^(k-1)32110 has primitive period
18k-9=6N-21. It stays below height five and is terminal-zero throughout.
Period and arbitrary-time coordinate queries use polynomial bit work
in the binary width and clock lengths, without materializing the orbit.
The finite local proof includes all collision endpoints and a unique
head marker proving primitive minimality. Six tests and the audit check
63 complete cycles, 3,104 phases, and three huge binary controls.

The same source differs in one height from the earlier silent wave and
first reaches height four at 6k-1. Hence there is no constant survival
horizon, and no finite exact preimage-language stabilization, for
height three. Stop the proposed graph-closure extension at that height;
larger depth caps cannot make that method close. The eight arithmetic
identities give an independent full-phase implementation of the earlier
packet mechanism. Adding r units at the head and r zeros also yields
the old PacketState(3k,r+1,(1,0^(r+1))) after one sweep. This entire
variable-height extension has chi=1 and cannot be canonical. Its old
counter applies when r<=3k-4; that bound must not be extended silently.
Stop the amplitude/residue catalogue here. Further work needs a closed
sequence on actual canonical return inputs or a demonstrated cost-bearing
auxiliary family outside the solved packet model. The active counting
objective remains unachieved.

**Completed test of an external orbit algorithm:** the exact sweep
transducer suggested the bounded-automatic-action framework of Bartholdi's
2026 preprint. The [orbit-relation theorem](../../orbit-relation-nonrational.md)
rules out a direct uniform application through finite-state coordinates.
Two existing silent waves make orbit membership exactly a coprimality
test. An explicit arithmetic witness defeats every common eventual
horizontal period, proving nonsemilinearity and excluding any single
asynchronous finite-state orbit recognizer, including nondeterministic
ones. The family itself has polynomial-time membership and first-clock
queries. This separates representation failure from computational hardness;
it supplies no canonical lower bound or width-dependent size bound.
Do not expand this into another automaton hierarchy. The constructive
target remains arithmetic transformations that handle interaction across
a canonical cut, with endpoint, clock, parity and construction cost.
The inverse-ramp proposal examined along the way was already the universal
word/transposed-stream construction in cap-cancellation, not a new map.

**Completed positive tree detour:** the
[one-guard comb theorem](../../last-guard-combs.md) describes 2^(n-3) distinct
cycles of primitive period 2n-1 at every width n>=3. An arbitrary comb
traversal proves their exact terminal histories and gives polynomial-time
membership, phase and arbitrary-time queries for their union. This is
the modified sweep Q with only the final guard, not the original A.
Direct canonical coverage fails: A_6^6 R_6=(2,0,2,0,2,0) has Q period 22
and is outside the family of period 11. Six tests and the independent
audit verify 1,023 source cycles, complete membership through width nine,
and 1,001-bit-time queries through width 1,000. Retain the uniform result;
do not expand the Q cycle catalogue without a new canonical bridge.

**Completed detour after that reassessment:** the
[guard-band representation](../../guard-band-map.md) converts the existing
guarded-whirling factorization into an exact weighted-boundary problem.
Its new all-width leaf-slide theorem proves that ordinary rotation and
only the final guard already connect all Catalan states. Explicitly
closing ordinary cycles and guard repairs from the canonical root must
therefore build C_n states, independently of p_n. The surface is connected,
has exactly binom(2n-2,n-3) bands, and has genus asymptotic to n C_n/8.
A polynomial control word connects any tree to the star when rotations
and guards can be selected independently; that freedom is not present
in the fixed Snaperz sweep. The audit checks 23,713 states and 2,058
control words. Do not expand the full-component atlas or pursue a
bounded-genus simplification of this surface. An implicit computation
of the canonical boundary would need a new cancellation or aggregation
rule; none is supplied by the topological interpretation. The original
counting objective remains open.

**Latest checkpoint suggestion:** seek an explicit nontrivial state S_n
and a uniform proof that it lies on the canonical orbit. This is a
positive reachability target, and the proof can be worthwhile even before
its visit time is known. A concrete existing example, rather than a new
discovery, is equation (9) of the
[unimodal-kernel theorem](../../unimodal-return-kernels.md#6-the-complete-all-width-kernel-classification):
for n=16h+1, h>=2, the orbit reaches

    (2,0,2,0,2,1,1,0)
      || (10,0,0,0,0,0,0,0,0,0,2,1,3,0,0,0)^(h-1)
      || (9,0,0,0,0,0,0,0,0)

at time n+442. A fixed finite carry certificate proves this for every h.
This is its first occurrence: after O_n the last coordinate remains one
through time 435, and the last occupied position remains positive during
the next eight falls, so no root return has occurred. Invertibility then
excludes any repeated state in the elapsed passage. This family and its
immediate continuation are already understood; retain them as examples,
not a reason to repeat the same search. A stronger next target is a new
uniformly constructible family with a reachability proof that also
transforms a growing return computation into smaller weighted problems.

**Delayed-checkpoint suggestion:** a distinct canonical state with first
hitting time at least exp(cn) would imply p_n>=exp(cn)+1. A first passage
between any two distinct states proved canonical suffices. Reachability
and exclusion of earlier hits are separate proof obligations; exhibiting
an occurrence at a large time alone does not exclude earlier laps.
The current seven-cell closed families below have cubic periods in mass,
with fast counting formulas. They establish neither exponential canonical
growth nor a lower bound against exact counting algorithms.
An all-length growth theorem needs the delayed visit for every sufficiently
large n; a proof on a subsequence establishes only the corresponding
subsequence bound. A nested passage that must complete two smaller
passages before its endpoint is a possible lower-bound mechanism, but
both canonical membership and that forced ordering would need proof.

**User direction, 15 September 2026:** keep the research internal. Outreach
was declined and its draft deleted. Do not make external review the next
research step unless the user changes this preference.

## Current bridge: simple critical-ring inputs contain canonical counting

The [critical canonical embedding](../../critical-canonical-embedding.md)
reuses the existing surplus-one buffers of periods four and eleven,
with their coprime period and parity decoder. The new realization is
in critical rings, with sources

    Y_4(n)=(0,1,3,1,1,0)||1^n,
    Y_11(n)=(0,3,0,2,1,1,0)||1^n.

Their initial normalized height is exactly two, and every input
occupancy is at most three. The leading zero and buffer's final zero
remain inert, so the last n coordinates evolve exactly as A_n^-1 on
O_n. One ring sweep is one inner sweep. The actual last ring bit is
the canonical terminal bit, without a separate marked observable.

The primitive ring periods are L_4=lcm(4,p_n) and L_11=lcm(11,p_n).
Then p_n=gcd(L_4,L_11), and the last-one count on the eleven-buffer lap
has the same parity as v_n. Two exact ring period queries and that parity
recover the physical pulse count, with widths n+6 and n+7. Construction
has linear coordinate cost and no orbit discovery. This is a reduction;
it proves neither a lower bound nor an accelerated canonical counter.

Every phase has permanent normalized heights 0,2,1 at the separator
and the last two buffer positions. Thus these cycles have unique
predecessors and never meet the binary-height section of noninvertibility.
Counting only that section's returns will not cover the embedded problem.
After n-1 steps the inner block is R_n, with full-ring height at least n:
the persistent-height-two theorem does not apply to an initial bound.

Five new tests and all 32 related tests pass. The
[audit](../../results/critical-canonical-embedding.json) checks 103755
whole-domain identities through inner width nine, fifty complete
critical-ring laps through canonical width 25, and exact contraction
ramps on ring widths 100009 and 100010. All nine source hashes verify.
Ring validation and canonical reference work are charged separately.

This gives the bulk/ring direction an explicit canonical target rather
than an unspecified coverage conjecture. A proposed critical-ring
algorithm using a small initial alphabet, small initial height, a fixed
prefix, or unique predecessors must be tested on these two unary families.
The buffers and gcd trick themselves are prior stopped-sweep work;
do not search for larger buffers or present their rediscovery as progress.

The height-three exploration preceding this bridge found no freely
branching recurrent travelling component for J^k=S^l with 1<=k<=6,
0<|l|<=k and heights kept in {0,1,2,3}. The fixed-length binary block
search completed widths through eleven, with macro time at most the
block width, and found only independent identity/bit-flip dynamics;
width twelve was completed only through macro time six before the
pair budget stopped it. The height-three preimage graph had not
stabilized at depth eighteen (25138 vertices). These are bounded
exploratory results, not general obstructions or evidence of positive
entropy. Do not expand the same catalogues without a new mechanism.

## Previous result: an exact critical-ring class with a sharp height threshold

The [height-two theorem](../../height-two-rings.md) classifies all critical
ring trajectories whose normalized parking height stays at most two.
Their eventual primitive periods are exactly 1, 3 and 10. Nonconstant
cycles are reached within five steps; the all-one fixed point within
fifteen. Eighteen sweeps suffice to find a return or reject the height
bound, uniformly in width. This yields exact binary-time endpoint and
occupancy-one queries in linear coordinate work plus time arithmetic.

The proof is computer-assisted, with a reproducible fixed finite
certificate. Repeated preimages of the legal height alphabet {0,1,2},
followed by exact cyclic-language reductions, stabilize after eighteen
rounds at a graph of 74 vertices and 80 edges. One component satisfies
J^3=id on all of its 347 seven-cell cones; twelve other components are
explicit spatial cycles of width at most ten. Their full time traces
prove the stated periods and transients. Graph construction is not
repeated for queries and is independent of the requested ring width.

The threshold is sharp: every phase of the existing cap-four wave has
parking height at most three, with height three attained, and its
primitive period is 3N-8. The silent final zero makes it a ring orbit
as well. Its known exact powers still work, so this is not a hardness
claim for height three.

Six dedicated tests and all 43 related tests pass. The
[audit](../../results/height-two-rings.json) compares 159570 initial height
words through width twelve with independent inverse gates, checks
14352 wave phases, and makes a 3322-bit-time query on a 100065-cell
word. It charges 312219 reference sweeps / 13629759 gates separately
from construction; all eleven source hashes verify.

For an infinite jointly stationary height lift bounded in {0,1,2},
the same graph proves J^30=id almost surely and zero temporal entropy
at density one. This excludes the critical geometric product law,
whose spatial height fluctuations are unbounded. General critical
entropy and the canonical pulse counter remain open. The ordinary
canonical dynamics also have a pinned boundary, so a ring period
cannot be substituted into the physical pulse formula.

A useful next direction is to seek exact transformations for the
height-three regime beyond the solved waves, including interactions
and their boundary clocks. The height-two result supplies a proved
base case, not a reduction from arbitrary canonical states.

## Previous detour: subcritical zero entropy and mixing transport

The [bulk entropy theorem](../../bulk-entropy.md) establishes two statements
about the infinite-line inverse rule I:

- Every jointly space/time stationary, spatially ergodic finite-mean law
  at density rho<1 has zero temporal entropy, without independence.
- Every density rho>1 admits a stationary mixing law with positive
  temporal entropy, as well as a spatially ergodic zero-entropy law.

For the second statement, let h be a binary sequence with at least two
zeroes between ones, and set x_i=c(1-h_i)-h_(i-1), c>=2. The existing
rigid-zero transport identity gives I x=S x exactly. A stationary
three-state Markov law with free-choice probability alpha has

    rho=c-(c+1)alpha/(1+2alpha),
    h_mu(I)=H_b(alpha)/(1+2alpha).

Choosing c=floor(rho)+1 and alpha=(c-rho)/(2rho-c+1) reaches every
rho>1. At c=3, alpha=1/2 the density is two, mean mass current is zero,
and temporal entropy is (log 2)/2 per sweep. The subsystem has
topological entropy log lambda, with lambda^3-lambda^2-1=0, lambda>1.

Below one, Birkhoff's negative drift gives permanent record separators
and finite autonomous Catalan blocks. Every finite window has a periodic
history; a bounded-period truncation proves zero entropy even when the
expected period is infinite. Spatial ergodicity is needed if the only
density assumption is an unconditional mean bound.

Five dedicated tests and all 36 related tests pass. The
[audit](../../results/bulk-entropy.json) checks 4266 independent inverse sweeps,
6141 exact cylinder certificates, 843 density parameters and six affine
local cones. All six source hashes verify.

The critical density and the entropy of the supercritical geometric
product law remain open. These correlated transport laws do not settle
either question. Their powers are exact translations, so positive entropy
does not imply a counting lower bound. This is a proved mathematical
detour, with no canonical pulse-count improvement yet.

A separate [singleton-prefix theorem](../../wave-prefix-color.md) rules out
prepending one singleton to any phase of a cap-four wave as a route to
the canonical orbit: eta is one throughout, while the canonical root
has eta zero. The proof covers unsupported arrival phases as well.
Longer prefixes and other canonical bridges remain outside its scope.

## Previous detour: the bulk adding machine is universal

The [universal odometer theorem](../../universal-odometer.md) resolves the
prime-power question left in the bulk power result. The existing
two-packet family has period 6k-9, hence exact period 3^a at
k=(3^a+9)/6 for every a>=3. The existing cap-four waves supply the
other prime powers. A new compact constructor combines at most two
silent blocks to give, for every modulus d, a Catalan cycle of width
at most 4d whose period is divisible by d and whose occupancies remain
at most five. It uses no source sweeps or integer factorization.

Thus d divides L_(4d), where L_n is the lcm of all Catalan periods
through width n. The subcritical geometric bulk orbit closures are
addition by one on the full profinite integers, and their stationary
point eigenvalues are exactly all roots of unity. The whole stationary
system remains nonergodic because the renewal geometry is invariant.
An analogous compact construction retains every factor of a supplied
permutation order within four times its degree, including powers of
three omitted by the older wave-only embedding.

Six new tests and all 35 related tests pass, including complete small
ordinary cycles, independent packet counts at huge binary parameters,
and padding checks for the full-permutation order consequence. This is
a proved connection between earlier finite families and the bulk theorem;
it does not reduce a canonical return clock. Retain the compact witnesses
as exact modular-clock examples, rather than treating the bulk result
as a canonical counting algorithm.

The [independent audit](../../results/universal-odometer.json) checks 265 complete
ordinary cycles, including every modulus through 256 and exact periods
3^3 through 3^7. Its 73080 reference sweeps / 5045978 gates are charged
separately from construction. Compact controls reach a 4585-bit modulus
and a 2997-bit physical width without expanding the state; the older
packet counter independently confirms each packet period in seven shorter
sweeps. All eight source hashes verify.

The direction check also confirmed that the ternary even-sector map is
prior work and that the general integer-contact conjecture is already
refuted by the period-21 family. Historical entries below retain their
chronological claims; consult their linked notes for the current status.

## Previous result: a complete branch-changing exchange base case

The [four-cell exchange theorem](../../four-cell-exchange.md) gives exact
membership, primitive periods, long powers, input-head sums, terminal-one
observations and inversion of the exchange clock at binary mass and time.
Its constructor needs at most nine E evaluations, or 81 local gates.
The full census follows from a disjoint all-mass partition into bounded
rotations/swaps, one embedded pair sweep and one cyclic counter.

At mass M the counter has E-period 4M-14 and accumulated input-head
sum M^2-12. Its macro increases a coordinate until a wrap, where the
return shortens from four exchanges to two. Arithmetic quotient and
remainder handle the wrap and changing gate branches without expanding
the long cycle. The other unbounded family has period M-1; all remaining
periods belong to {1,2,3,4,6,8,9}. The head-one induced map is E_3 P^2,
so this also solves that particular three-cell return family exactly.

This is a mathematical detour and an exact base case for return-program
evaluation. It does not close the family as width grows. In particular,
the head sum is the exchange clock, and the terminal bit is sampled at
E boundaries; neither is silently substituted for ordinary pulse data.
The existing exchange embedding warns that general larger-width E powers
retain ordinary sweep computations. A further canonical reduction must
actually reach the proved base domain or generalize its arithmetic rule.
Five dedicated tests pass, including exhaustive small mass shells and
1001-bit coordinate controls.

The [all-width exchange chamber](../../exchange-chamber.md) makes E a rotation
after subtracting (N-1,N-2,...,N-2,0). Its threshold is N^2-3N+3; its
periods divide N and its period-d exchange clock is
(d/N)(M+2N-3). It has a direct exact necklace census and shows that the
full positive-head exchange cycle count is asymptotic to M^(N-1)/N!
at fixed N. An explicit bound gives period N with probability tending
to one when M/N^3 tends to infinity. This is another useful structural
connection, but the chamber is empty on the canonical diagonal from
width four onward. Generalizing its boundary dynamics, rather than
assuming that high-mass behavior extends to M=N, is the unresolved step.

The joint audit exhausts 135750 states and 30168 complete cycles at
widths one through four and masses through forty, verifies 259159
clock inversions, and checks 92368 chamber states through width ten.
The large controls include 5001-bit E times and width 100. Reference
iteration and construction are charged separately. All 56 related
tests pass and all nine audit source hashes verify.

## Previous result: the contact/particle reflection bridge

The [suffix-extension experiment](../../double-one-return.md) is also resolved
at its intended scope. Appending one cell changes the five-cell macro
clock on valid Catalan states: (1,1,2,1,0,1) returns in 16 sweeps rather
than 11, and (1,1,2,1,1,0) in 12 rather than 17. The broader (1,1,y)
section closes after two head-one returns, but its map is E F_(3,1) E^-1.
Its clock differs from the existing natural clock by the change in head.
An explicit phase from the two-zero section also gives a telescoping
terminal-count correction. Retain the exact adapter and the new bounded
inverse-exchange implementation; do not relabel this as a new counting
reduction. Eight dedicated tests verify its scope, including binary mass.

The [reflection bridge](../../reflection-bridge.md) proves
D_n=A_n^(n-1)K_n on the entire Catalan domain. The proof combines the
positive suffix triangle's idle-separator lemma with the prime-contact
recursion and the particle forest identity. It does not assume that
root anchoring determines a reversor on foreign cycles.

This transfers the newer fixed-point counts and polynomial rank
constructors to the old contact K, at phase 1-n. It also gives the
independent forward diagonal r_m(Kx)=r_m(A^(n-m)x). Both constructions
have quadratic gate cost on Catalan words. Their product is the already
known power A^(n-1), so using these two reflections together supplies
no additional independent orbit symmetry. Seven dedicated tests cover
all states through width nine and supplied ranks through width 32.

Retain the bridge when moving between tree cuts and particle first
passages. The next counting step must still identify the canonical
partner endpoint and its clock; this identity alone solves neither.

The joint audit covers 23713 Catalan states, 116279 inverse-exchange
inputs, 3002 arbitrary-mass first returns, 6917 Catalan phase/count
transports and 139 supplied fixed-point ranks. The five large controls
use 1443 construction gates at masses up to 1002 bits, with their
algebraic checks charged separately. All 92 related tests pass and all
17 saved source hashes verify.

For the next return-map attempt, require a genuine change to the
retained family or a proved long-iterate shortcut with an exact clock.
Two leading ones and the earlier alternating contact sections now have
explicit equivalences to the old family. As a mathematical detour,
the bridge makes the tree-cut and particle descriptions interchangeable;
new cut identities can be tested in either description without treating
their two reversors as independent symmetries.

## Constructive result: a polynomial binary-mass six-cell counter

The [complete interval compiler](../../six-cell-interval-counter.md) is now
implemented and connected to the affine interval-orbit algorithm. Its
bounded symbolic return program constructs every endpoint isometry,
clock and terminal-count weight, and checks whole-interval source/image
partitions. A singleton marker selects the input orbit. The resulting
six-cell period and terminal count take polynomial work in log(M+2),
including construction; no O(M) section loop remains in the algorithm.

The previous counter is used only for branches proved short or reducible
to smaller solved systems. A runtime check excludes its unbounded section
mode from these fallbacks. Twenty regression tests include complete small
ordinary cycles, all pieces of a 1001-bit mass model, an independent
product family with a 1002-bit number of section returns, and a coupled
period-3657 cycle checked by literal gates.

This is an actual successful compact interval-counting construction,
outside the previously rejected full-domain orders. Its width is fixed
at six; the next main question is whether the induced-section construction
admits controlled growth as width increases. Fixed-width polynomial binary
mass is not a canonical subexponential bound and does not complete the goal.

## Fixed-width checkpoint: weighted subtraction passages with modular coordinates

The [nine-cell controller](../../nine-prefix-four-controller.md) has 63 exact
unbounded modes. Thirty-five lifted routes have zero drift, sixteen move
along one coordinate pair and twelve move along two pairs simultaneously.
Every lifted lap has at most twenty H returns. Taking the minimum of the
competing exit bounds gives exact first visits and positive returns to
the core with two coordinates below seventeen, in polynomial bit time.
The audit checks 5103 ordinary passages and all binary modes. This alone
does not accelerate canonical counting: canonical suffix mass is below
the chosen core threshold.

The substantive new ingredient is the [exact subtraction passage](../../nine-prefix-four-subtraction.md).
For X(u,v,b)=(4u+2,b,4v+1,6,13), u,v>=9,b>=35, its positive first core
return ends in the section with last coordinates (2,14). Put

    (r,s,t)=(4u,4v-2,b-33).

After fixed target-coordinate shifts, the endpoint is (r+t,s-r,r) if
r<s and (s,r-s,s+t) if r>s. The entrance, maximal translated laps,
first final-boundary visit, ordinary clock and terminal count are all
certified on unbounded domains. Terminal parity is exactly [u>=v].

At fixed total mass M, set N=M-61 and (x,y)=(r,r+s). Both branches become
the single modular matrix B=[-1,1;1,0], up to common negation selecting
the ordered positive representative. B^2 is the inverse of the usual
Arnold cat-map matrix. This transports gcd(N,x,y) and the quadratic
form x^2+xy-y^2 with a sign change modulo N. These are identities between
specified source and target charts, not global Snaperz invariants or a
whole-orbit conjugacy. The audit has 432 ordinary first-return controls,
7600 algebraic triple controls and five enormous binary cases.

The [102-core-return branch](../../nine-prefix-four-source-return.md) is now
certified on an unbounded source domain, with update

    (u,v,b) -> (u,v-u-2,b+4u+8).

Its conditions are u>=10 divisible by ten, odd v-u>=11, and b>=39 with
b=19 mod 20. Writing u=10U+10,v=u+2D+11,b=20B+39 gives a quadratic
ordinary clock, terminal count 240U+5D+10B+358, and H count
168U+4D+8B+253. The proof uses 102 native rules, five symbolic lap sums
and 83 explicit controller steps. It excludes every earlier broad-X
visit. Five new tests pass, with 27 ordinary first-X controls and five
enormous binary comparisons.

This branch changes b mod 20 to seven, so it is not closed under repeated
application. In the earlier X coordinates it is (x,y)->(x,y-x-8), becoming
a shear after shifting x by eight. The earlier same-chart gcd is not
globally conserved: X(90,107,39)->X(90,15,407) changes it from six to two.
The original single-passage modular identity is unaffected.

Keep these exact arithmetic passages as structural results. Following
the focus reassessment above, do not make enumeration of the remaining
nine-cell residue branches the next main task. Neither canonical
reachability nor a growing-width reduction has been shown, and 102
existing first-core queries already had polynomial binary-mass cost.

## Previous constructive step: complete eight-cell prefix periods

The [all-width H adapter](../../prefix-four-return.md) is proved and implemented.
On positive suffixes its map is G=E P^7 A^5, conjugate through E to the
existing F_(7,5). The clock difference and exact terminal-one difference
are endpoint corrections. This identifies the growing-width problem
precisely; it does not give a new way to iterate the retained family.
The audit checks 2001 nonempty first returns, 1286 phase transports,
canonical counts through width twenty and binary masses at width 41.

The [eight-cell interval counter](../../eight-prefix-four-interval.md) now
completely counts H(a,b,c,d), for all nonnegative suffixes, in polynomial
bit cost in binary mass M. Periods are O(M^3). The next step left by the
earlier [controller theorem](../../eight-prefix-four-controller.md) is finished.

The same 43 controller rules are certified with their three free source
coordinates at least sixteen, shrinking the core to two coordinates
below sixteen. At fixed mass, choose the first interior defect, the
first other small coordinate and a residue modulo forty. There are at
most 82560 disjoint interval charts, independently of mass. The complete
native H partition has 1935 unbounded boxes, certified from 458 symbolic
pre-states with exact disjointness and coverage checks.

The twelve drifting lifted controller laps have an additional identity:
their clocks depend only on mass and control mode. Thus guarded lap
summation gives affine weights on the source interval. Whole first-core
returns have endpoint slopes +40,-40,0,0, and become interval isometries
after ranking. Forward closure of whole charts supplies a finite closed
permutation; the weighted component counter then gives complete periods.
All construction costs are included. Zero-headed suffixes separate into
the six-cycle prefix and the independently counted three-cell suffix.

The new audit checks every native box at a corner and a binary input,
715 ranked small states, 250 complete ordinary cycles, and 1302 numerical
first-core controls across 384 whole charts. Three 1000-bit-parameter
counts use at most ten pieces and agree with independent individual-H
replays. These examples have short H itineraries. A generic construction
has 30808 charts and 44789 pieces covering 176867 section points; its
coverage is certified but its full weighted count was not completed as
a benchmark. The implementation's large constants are a practical limit.

The next mathematical question is whether the two-small-coordinate
reduction generalizes to the next suffix width, and whether another
exact reduction handles the remaining dimension. At width nine, fixed
mass and two bounded coordinates leave two free dimensions, so the
one-dimensional interval theorem does not apply automatically. Require
a new closed section or structure theorem before expanding large tables.
Improving the generic eight-cell benchmark is secondary to that question.
The growing-width canonical subexponential objective remains open.

## Constructive continuation: a complete four-one-prefix family

The [four-one-prefix counter](../../seven-prefix-four.md) completely solves
the ordinary periods and observations from H(a,c,d)=(1,1,1,1,a,c,d) for
arbitrary nonnegative parameters, with polynomial bit cost in binary
mass. The proof uses an exact smaller induced system and a closed interior.

Every positive H return has two head-one returns if a=0 and four otherwise.
The 311-piece unbounded certificate checks endpoints, clocks, terminal
observations and absence of an intervening Q visit. Thus all Q visits on
these cycles have b=1, and this is a closed part of the Q return map.

On a>=9,c>=15,d>=2, the coordinates (a,c-6,d+7) rotate cyclically.
The complement is invariant and has 26 disjoint interval charts at fixed
mass. Its ranked returns are interval isometries with affine weights.
The existing interval component counter therefore gives complete periods
throughout this family. Periods are O(M^2).

Q(1,1,58), Q(1,49,10) and Q(1,50,9) now have exact periods 815,6646,6646.
The combined seven_boundary_prefix_counter dispatches b=1 to the complete
counter and b>=2 to the preceding strongest corner counter. All 1830
mass-64 sources are checked: 1751 full periods and 79 exact stops, adding
fourteen completions and retaining all 1737 preceding complete results.
Forty-two related tests pass. The audit includes all 311 native rules,
8216 ranked states, 407 complete ordinary cycles, independent separated
binary formulas, and binary phase controls with 2015- and 2018-bit periods.
All 42 source hashes verify.

The later all-width adapter and complete eight-cell construction above
follow the suffix-width direction. The remaining seven-cell b>=2 stops
are an alternative continuation. No growing-width complexity bound or
exponential canonical-period theorem follows from the fixed-width result.

## Constructive continuation: four more exact corner passages

The [four new passages](../../seven-boundary-corner-transfers.md) are proved
and integrated with three_lower=0, extra_transfers=True. Seven unbounded
certificate cases check 41 final boxes and 192 pre-states. The passages
sum four-, six- and nine-unit shifts with exact clocks and terminal
counts. Modulus 36 handles division by nine in corner profiles; the
existing modulus-120 interval charts are unchanged.

Both Q(b,2,1) and Q(b,2,4), b>=18, now have complete positive first-Q
return constructions: 37 and 36 rules across their 36 residue domains.
The first two proposed transfers did not cover two odd residue classes;
following their remaining branches produced the two front transfers that
complete the families. The branch cap remains 2048.

All 1830 mass-64 Q inputs agree with independent numerical iteration.
With the separated-family rule, there are 1737 cycles and 93 exits,
with 154 additional completions and all 1583 prior complete answers retained.
Seventeen exits occur at time zero. Thirty-four related tests pass.
All 1039 collected successful
native rules have ordinary and binary controls (one binary control uses
direct product-cycle arithmetic); all ten audit reports
and their hashes verify. Million-parameter examples have exact periods
1388921166866 and 3500094333830. Binary versions with 1009-bit parameters
have 2018- and 2019-bit periods, checked by every numerical Q return.

At this earlier stage the next stop families had b=1. Examples were
Q(1,1,58), Q(1,49,10) and Q(1,50,9). The installed separation rule
settles Q(1,0,c): its canonical four-cell prefix has period six and a
permanent zero separates the pair (c,1). For every c>=0, its primitive
period and positive first-Q clock are lcm(6,c+1), terminal-one count is
p/(c+1), head-one count p/3, and Q/Sigma counts one. Thirteen ordinary
controls agree. Its modulo-six formula fits the existing profiles, and
all c<=149 plus binary examples in every residue class pass new tests.
The separated decomposition does not extend directly to every b=1
source. The later first-H reduction above nevertheless settles that whole
family through an induced map. A complete width-seven counter and the
growing-width goal remain open.

## Constructive continuation: using the transfer at every C>=0

The [three-unit extension](../../seven-boundary-three-extension.md) is now
integrated into the primitive, symbolic, numerical and corner engines.
Use three_lower=0 in the corner counter; the old value twelve remains
the default for comparison. The exact identity, first-return avoidance
and polynomial construction proof are unchanged on the larger guard.

Q(19,3,30) and Q(21,7,24) now give complete periods 18576 and 28028.
All 1830 mass-64 Q sources have been checked against independent Q
iteration and the old guard: 1583 cycles and 247 exits, with 96 new
completions and all 1487 old complete answers retained. The collected
profiles have 1002 successful certificates / 1016 rules and 34 failures.
Every successful rule has ordinary and binary controls. Twenty-four
related tests pass; all nine audit reports and their hashes verify.

The earlier Q(b,3,6) and Q(b,3,10) blockers are now resolved by complete
unbounded first-return families. Q(b,2,1) and Q(b,2,4) still identify
unfinished branches. The next target is to sum their repeated transfers,
then test closure again. The full width-seven counter and the original
growing-width objective remain open.

## Constructive continuation: closing certified corner excursions

The [corner-continuation counter](../../seven-boundary-corners.md) now closes
the previously stopped Q(5001,3,4992) orbit. Its primitive period is
425027303144, with 212377550 terminal-one visits, 339662100 head-one
returns and 13958 Q/Sigma visits. A complete corner-phase cycle needs
24 corner returns. Independent numerical iteration of every Q return
confirms both this phase and the original source phase.

The new mechanism is a finite-section composition lemma. A native first
Q return from a corner, followed when necessary by the existing first
corner calculation, is a positive first corner return. At most 972
distinct corners occur at fixed mass. Composing certified returns thus
closes a primitive cycle or stops at the first uncertified profile.
On closure, the entrance clock is not added again to the complete period.

The native constructor fixes the two small parameters and the large
parameter's residue modulo twelve, then certifies its entire unbounded
ray. Its fixed 2048-operation branch cap discards a failed profile's
partial results. The full algorithm has polynomial bit cost in log(M+2),
including construction, but can return an exact stopped passage instead
of a period. An initial uncertified corner gives a time-zero exit.

Sixteen related tests pass. All 1830 mass-64 Q inputs agree with an
independent numerical Q walk: 1487 cycles, 343 exits, including 51
time-zero exits. The audit collects 978 certified native profiles with
992 rules and 53 unfinished profiles. Every successful rule has ordinary
and binary controls. Fifteen ordinary counter replays cover 1070314
sweeps. A 1007-bit parameter closes through the same 24 corner profiles,
giving a 3020-bit period and a 1008-bit Q count. All twenty-nine source
hashes verify; the huge cycle is not claimed to have been replayed.

Actual remaining stops include Q(43,3,6) and Q(39,3,10), reached from
Q(19,3,30) and Q(21,7,24). Their failed symbolic rays start at larger
b, because certification requires the whole residue profile. Together
with Q(b,2,1) and Q(b,2,4), these provide specific unbounded branches
for the next arithmetic-transfer search. Do not enlarge the cap as a
substitute for summing the repetitions. Complete seven-cell coverage
and the growing-width canonical objective remain unachieved.

The following transfer was subsequently integrated as described above:
the sixteen-return identity on (1,1,u,2,2,A,C) extends from C>=12 to
C>=0, retaining u>=7, A>=10, the endpoint shift (u+3,A-3), clock
2M+21 and fifteen terminal-one visits. Its unbounded certificate checks
eighteen final boxes / 94 pre-states; 63 independent ordinary controls
use 5187 sweeps. A temporary compiler probe changing only this guard
completes all twelve b-residue classes of Q(b,3,6) and Q(b,3,10), b>=18,
with 847 and 890 pre-states. The native and numerical engines now expose
both guards, and the affected audits and corner closure have been rerun.
The exact verifier invocation is in the corner-continuation document.

## Constructive continuation: lowering the stopping threshold to eighteen

The [threshold extension](../../seven-boundary-threshold.md) proves the same
period-or-first-corner algorithm whenever b>=1 and at least two Q
parameters are >=18. All 64 bulk polynomial identities remain unchanged.
The full prefix guards now have maximum 33. Complete face coverage uses
945 rules on 576 unbounded residue boxes, incorporating the proved thin
transfer at A>=2. No minimality of threshold 18 is claimed.

There are at most 6360 charts, 750 raw pieces per chart and 972 corners
at fixed mass. Singleton endpoint normalization handles bounded branches
whose off-domain symbolic slopes do not conserve mass. The weighted
component proof still gives polynomial total bit cost in log(M+2), and
the counted ordinary clock is O(M^4). The API uses the explicit option
bound=18, retaining the default 64 computations for comparison.

Thirty related tests pass. The new audit checks all 945 face rules against
ordinary sweeps and binary numerical controls, thirteen ordinary counter
replays, every one of the 894 admissible mass-64 sources, and all 6360
charts at two masses including a 501-bit mass. Four binary closed-family
controls and additive transport from an old stopping point also pass.
All twenty-six source hashes and the five refreshed earlier reports
verify.

Q(66,9871,59) and Q(67,3,926) now give full primitive periods 2387601371
and 17259012, respectively. Q(5001,3,4992) passes its old corner and
reaches Q(9972,12,12) after 106006117762 sweeps. The next concrete target
is an outgoing first-Sigma_18 return for Q(b,12,12), or a broader section
that handles it. Any additional corner edge must preserve positive first
Sigma returns; skipping intervening corner states would invalidate the
component accounting. A complete seven-cell solver and the growing-width
canonical goal remain unresolved.

## Constructive continuation: exact periods or first-corner passages

The [weighted interval component counter](../../seven-boundary-interval.md) is
now implemented. For every Q(b,a,c) with b>=1 and at least two parameters
>=64, it computes the primitive period when the Q orbit avoids corners,
or the exact first visit to a corner with two parameters below 64. Both
answers include ordinary clock and terminal/head-one/Q/Sigma counts.
Total bit cost, including native graph construction, is polynomial in
log(M+2). The counted clock is also bounded by O(M^4) at fixed width.

The constructor explores a forward-closed set of whole Sigma charts and
verifies source coverage and injective target intervals. Corner targets
are stopping vertices. Cutting the source's incoming edge turns its
undirected component into exactly the requested forward passage or its
full cycle. Source-vertex weights retain the closing return in the latter
case. Endpoint markers distinguish the two outcomes. A bulk entrance is
added only to a first-corner answer; a full period is phase-independent.

Five tests pass. Fifteen ordinary replays cover ten cycles and five exits.
Nine larger cases agree with both numerical Q iteration and an explicit
directed interval walk. All 1276 admissible mass-160 sources agree, with
378 cycles, 898 exits and 301 distinct corner endpoints. Four binary
closed-family controls reach 2703-bit periods. A first-corner query with
1007-bit Sigma count and 3021-bit clock uses 84 charts and 89 rounds;
one-step phase transport checks its weight consistency. All twenty-three
source hashes verify.

The next target is now concrete: compute outgoing passages from the
corner families actually reached by this counter, or enlarge the section
to avoid forcing those computations through Q. Finite corner count at
fixed mass does not make their outgoing passage computation cheap.
Corner closure, a complete width-seven solver and a growing-width
subexponential construction remain open.

## Constructive continuation: native weighted interval returns through the bulk

The [first-Sigma interval compiler](../../seven-boundary-section.md) now combines
the complete face rules with bulk exits. Fixed-mass charts use one
coordinate modulo 120, supporting native moduli and all bulk drift
divisors. All intermediate guards are affine restrictions; maximal drift
counts are affine on each chart. Endpoints remain interval isometries and
clock degree at most three. A full-guard periodic bulk branch is impossible
because a first Q return from outside cannot enter a closed Q component.

The uniform bound is 600 raw pieces per chart, with at most 22920 charts,
independent of binary mass. Complete constructions at M=10000 and
M=2^1000+7 use 23386 and 23251 pieces, respectively, with at most two
per chart in those audits. Four tests pass; 3214 numerical comparisons
include 2472 compressed multi-Q passages, and 46 ordinary first-Sigma
replays check 1815479 sweeps. All twenty-one source hashes verify.

The subsequent component counter above implements this native map
interface, including forward chart closure, the incoming-edge cut and
corner labels. Corner returns, a complete width-seven solver and the
growing-width subexponential bound remain open.

## Constructive continuation: all three two-large-parameter faces

The [complete face theorem](../../seven-boundary-faces.md) proves the positive
first Q return whenever b>=1 and at least two of b,a,c are >=64. Three
large parameters use the existing bulk table. Exactly two large parameters
use 956 rules on 576 residue boxes, with 69684 symbolic pre-states.
Only a=3 and a=7 require modulus twelve; the other five source families
use modulus four. All clocks have degree at most three. Five tests and
956 ordinary first-return replays pass, with 956 additional binary controls
and eighteen verified source hashes.

The [extended thin transfer](../../seven-boundary-thin-transfer.md) lowers its
middle guard from A>=8 to A>=2. Four new tests, 84 ordinary passages and
all nineteen related tests pass; dependent audits have been refreshed.
It resolves Q(12,0,c), but extending first-Q coverage to all one-large
corners still leaves unsummed passages. Their occurrence is a limitation
of the current return program, not a lower bound for counting.

The subsequent interval compiler above now combines the two-large face
rules with bulk exit into native first-Sigma maps. Complete their global
weighted component interface next. The corner sources have only one
unbounded parameter and may require a broader section or a separate
recursion. Do not infer a full period from a source family that has not
closed.

## Constructive continuation: complete large-parameter boundary passages

The [bulk passage theorem](../../seven-boundary-bulk.md) covers every
Q(b,a,c)=(1,1,b,1,a,c,1) with b,a,c>=64. Its 64 modulo-four first-return
rules are proved on complete unbounded boxes: 4387 symbolic pre-states,
at most 150 operations and six wide drifts per rule. Endpoint maps
permute the parameters and add constant shifts; clocks are quadratic,
and terminal/head-one counts are affine.

The residue map is a permutation with 26 cycles. On 38 residues, composing
at most twelve Q returns gives the identity. On the other 26, one
primitive residue cycle transfers mass between exactly two coordinates.
Every summed clock/count polynomial is invariant under that transfer.
Guards derived from all intermediate Q states have thresholds at most 79.
One division therefore sums all valid drift repetitions, followed by a
bounded prefix check. Periodic cases check each return to avoid counting
multiple copies of a smaller primitive cycle.

This gives an exact polynomial-binary-mass counter to the first small
Q visit, or the primitive period when no such visit occurs. Eleven tests
pass. Separate audits replay 128 first returns and 128 complete passages
(90 exits and 38 cycles), with 64 binary queries reaching 1004-bit
parameters and 3010-bit passage clocks. These are actual unbounded
transformations, not fitted rules or finite-horizon coverage claims.

The next target is the small-coordinate section. Complete those outgoing
returns, particularly a=2 at the new b residues, and compose them with
the proved bulk exit. The full section must close before claiming an
orbit counter. If using weighted interval counting, establish the induced
interval maps and construction cost explicitly. Fixed-width seven still
does not supply a growing-width canonical bound.

## Constructive continuation: nested returns close the full a=3 source domain

The [outer-transfer theorem and modulo-twelve compiler](../../seven-boundary-outer-return.md)
prove complete positive first Q returns from (1,1,b,1,3,c,1), b>=18,
c>=19. There are 153 rules on 144 residue quadrants. The complete
unbounded calculation has 25217 pre-states, maximum depth 1805 and at
most 59 arithmetic jumps. Clocks have degree at most three, counts at
most two. Exact geometric partition checks cover every initial quadrant.

The essential new passage is F(A,C,D)=(1,1,9,1,A,C,D) to
F(A,C+4,D-4), for A>=17,C>=14,D>=27 and residues (1,2,3) mod 4.
Its clock is ((M+8)^2+4)/2, terminal count 5(M+8)/2, T count 4M+20.
Two positive F-section returns prove it via parameter rotations
(A,C,D)->(C+2,D+7,A-9)->(A,C+4,D-4). Both avoid Q. Summing all
(D-23)/4 outer laps gives a cubic passage clock with one division.

This resolves the two exceptional a=3 input quadrants, (b,c)=(7,8)
or (11,8) modulo twelve; merely increasing the previous replay cap did
not terminate them uniformly. The sixteen-return three-unit transfer is
also now integrated. Sparse exact polynomials replace the old quadratic
bivariate-only clock representation in the general proof constructor.

Eight tests and a [306-return audit](../../results/seven-boundary-a3-rules.json)
pass. The ordinary audit exercises all 153 rules using 1871625 sweeps /
11229750 gates. Binary numerical-jump controls reach 1004-bit parameters
and 3010-bit elapsed time. All seventeen source hashes verify.

The source domain is still not invariant. For example (b,a,c)=(67,3,20)
returns to (67,2,21), outside the old b=2 mod 4 reset family. The next
constructive target is a=2 at general b residues and the remaining small
boundary faces. A closed induced system and its full orbit counter remain
missing, as does any growing-width subexponential construction bound.

## Constructive continuation: uniform returns for three boundary resets

The [unbounded reset compiler](../../seven-boundary-reset-rules.md) now covers
every source (1,1,b,1,a,c,1) with b>=18, a=4,5,6, c>=19. Splitting
b,c modulo four produces 49 complete native first-return rules, with
affine endpoints and at most quadratic clock weights. The exact symbolic
calculation terminates on the whole infinite domain: 3057 pre-states,
at most 148 operations and four arithmetic jumps per branch. An exact
disjoint geometric partition check independently proves coverage of each
of the 48 residue quadrants.

The new d=4 case completes the eight-return drift. A six-return thin
drift is also proved, but this particular table never uses it. The a=6
return is especially simple: (b,6,c) -> (c-1,b+6,1), with clock
5b+4c+88 and 21 terminal visits. Other cases change b's residue or reach
small b; the old parameter q need not survive.

All 49 rules are exercised by 768 independent ordinary first-return
replays (838944 sweeps / 5033664 gates). Binary controls compare their
polynomial weights with a separate numeric execution of proved drifts.
The [saved audit](../../results/seven-boundary-reset-rules.json) records eleven
source hashes; all twelve reset/boundary tests pass.

This does not close the four remaining original channel residues: for
example (b,a,c)=(18,5,24) returns to (17,5,25), outside the table's guard.
The next sources are the small-c target faces, small-b targets such as
3 and 5, and a=3 at b residues other than two modulo four. The finite
compiled source rules are a positive counting primitive, not yet an
invariant interval graph or a complete seven-cell counter.

The next uncovered paths have a [proved sixteen-return transfer](../../seven-boundary-three-transfer.md):
(1,1,u,2,2,A,C) -> (1,1,u+3,2,2,A-3,C) for u>=7,A>=10,C>=12,
with clock 2M+21 and fifteen terminal visits. It avoids Q throughout.
One division sums all repetitions until A lies in {7,8,9}. Its unbounded
certificate has three final boxes; tests independently replay 36 primitive
and 284 repeated passages. Its division-by-three residue tracking is now
integrated in the general compiler above, along with division by four and
the new outer transfer needed for complete a=3 coverage.

## Constructive continuation: complete seven-cell cycles on one channel residue

The [boundary-cycle theorem](../../seven-boundary-cycles.md) now closes the
channel family Y=(1,2,0,2,4q,A,4) for every q>=5 and A>=20 divisible
by five. With M=4q+A+9, its primitive period is
(A/5+1)[q(M+12)+5] and terminal-one count q(A+5)+1. This is a full
ordinary-cycle result, evaluated with bounded binary arithmetic.

The new broad boundary is Q={(1,1,b,1,a,c,1)}. At b=4q-2, three exact
positive first returns preserve q and send (a,c) to (a-5,c+5) for a>=7,
to (c-3,5) at a=2, and to (c-1,4) at a=3, on their stated guards.
Every clock is q(M+12)+5; terminal counts are 5q with one extra visit
on reset. On the two closed families a=r+5j, c=7-r+5(s-j), r=2 or 3,
the map is j -> j-1 modulo s+1. First-return minimality proves both
the primitive ordinary period and disjointness of the two cycles.

Eight unbounded certificates prove a transferable four-unit drift,
the three reset/decrement bridges and W's first Q entrance. Seven tests
include 207 positive boundary returns, 180 W entrances and 96 complete
ordinary-cycle replays. The [independent audit](../../results/seven-boundary-cycles.json)
checks the complete boundary visit sets (560 states) and 32 first
channel-to-boundary root times, using 292120 ordinary sweeps / 1752720
gates. All thirteen source hashes verify, and all nineteen related tests
pass. The original channel with A divisible by five
reaches K(q,3,A+4), giving the formula above. The other four channel
residues, complete fixed-width-seven coverage and a growing-width bound
remain open. The subsequent reset compiler above constructs a=4,5,6
returns, including their excursions outside the old drift region. Its
outgoing target families still need closure.

## Constructive continuation: polynomial weights and native channel compilation

The [polynomial interval-orbit extension](../../polynomial-interval-orbits.md)
is proved and implemented. Power sums fold dense integer polynomials
without increasing degree; shared residue cuts preserve the m+4s bound.
Coefficient lengths and arithmetic work remain polynomial even when
degree is an input parameter. The existing affine and six-cell code
shares the same pairing schedule and passes its regression tests.

The original seven-cell channel compiles into five residue charts, five
reflected pairings and at most ten quadratic-weight pieces. The
[continuation theorem](../../seven-channel-followup.md) now covers every one
of its endpoints Z=(1,1,B,4q,3,4,e), q>=5, B>=12, 2<=e<=6. One or two
consecutive first S returns reach W=(1,1,B,4,3,4q,e), with total clock
(q-1)(M+12) and terminal count 5(q-1). Four unbounded symbolic identities
prove the continuation; 320 ordinary first-return replays check it.

Combining these actual native edges gives thirteen pairings and eighteen
weight pieces, with two or three returns per path. At a 1001-bit mass,
the full weighted output represents Theta(M) connected paths using at
most five polynomial pieces. Their component weights are passage weights,
not full seven-cell periods: W's outgoing return is absent from this
compiler. The subsequent boundary theorem above reaches a coarser section
from W and closes one residue class. Degree is no longer the missing
primitive; the remaining work is return coverage and construction bounds
as width grows.

The [polynomial audit](../../results/polynomial-interval-orbits.json) also
checks complete native six-cell return-gap moments. Independent ordinary
replay gives (sum gaps, sum squares, sum cubes, terminal count, returns)
=(3657,81269,2201613,315,299). A 1001-bit product family supplies an
independent moment formula, and the seven-cell control checks both
marked paths and the entire compressed output. Sixteen source hashes
record the audited implementation.

## Constructive continuation: a nested seven-cell channel

The [seven-cell passage theorem](../../seven-cell-nested-channel.md) removes
two unbounded levels of repetition in one exact first-entrance calculation.
For X(q,A,C)=(1,1,2,3,4q,A,C), q>=5, A>=14, C>=7, put
j=floor((A-14)/5) and M=4q+A+C+7. The first entrance to head one with
four tail coordinates <=6 has clock j[q(M+12)+5]+4q+(A-5j)+11,
terminal count 5qj+4 and an explicit endpoint with only two large cells.
A finite symbolic certificate proves normal eight-return shifts, a
ten-return wrap and the final eight-return exit, including absence of
earlier section visits. This yields cubic-time passages evaluated using
one division and bounded binary arithmetic.

A separately certified nine-return entrance makes this an actual
positive section return from Y(q,A)=(1,2,0,2,4q,A,4), q>=5, A>=19.
Put k=floor((A-14)/5), a=A-5k and M=4q+A+9. Its endpoint is
(1,1,5k+12,4q,3,4,a-12), clock k[q(M+12)+5]+4q+a+9 and terminal
count 5qk+4. No intervening ordinary state belongs to the section.
At fixed M and q=q_0+5t, endpoint coordinates are affine, while second
clock and count differences are respectively -40(M+12) and -200.
Therefore the natural residue-refined compilation needs polynomial
weights; retaining only affine weights costs Omega(M) pieces on this
family alone. This is a specific representation bound with an evident
extension, now implemented above, not a seven-cell counting lower bound.

All twelve channel/arithmetic-section regression tests pass. The new
audit independently replays 837 primitive branch cases, including all
residues in its stated ranges, in 57741 physical sweeps / 346446 gates.
The complete channel tests additionally replay 525 first entrances,
360 positive first returns and 33 whole controller laps. Nine audit
source hashes record the exact implementation.

The initial bounded exploration was incomplete: increasing its threshold
and depth revealed longer controller loops rather than a finite complete
classification. The useful next action is to find further parameterized
controller identities and establish coverage, not to equate the finite
probe with a seven-cell theorem. This family is not claimed canonically
reachable at growing width. Fixed-width seven remains unsolved. Any
interval integration must use the polynomial weights above rather than
silently treating these clocks as affine.

## Constructive continuation: affine interval-orbit sums

The [affine-weight extension](../../affine-interval-orbits.md) is now proved and
implemented. Periodic weight transfers use arithmetic-progression sums;
shared endpoint residues keep the live piece count within m+4s after s
transfers. Coefficient bit lengths remain polynomial. The unchanged AHT
pairing schedule then supplies polynomial total work in k,m,d,B,log N.
The implementation includes the complete pairing algorithm and singleton
marker selection, plus a coarse component filter for a requested orbit.

Five tests check complete small single-pairing domains, 2000 arbitrary
systems against explicit orbit sums, signed weights and residue folds.
Large controls use a 5001-bit interval, gcd mergers, reflections and a
500-stage Fibonacci rotation. The six-cell interval compiler and its paid
integration are now complete; no growing-width canonical counting bound
follows yet.

## Constructive continuation: one-parameter six-cell return section

The [six-cell section](../../six-cell-arithmetic-section.md) replaces a growing
cycle catalogue with an exact induced map. After head-one normalization,
let S contain tails with at least three coordinates <=5. A 741-box proof
shows that every tail either belongs to one of two smaller systems,
closes within twelve head-one returns, reaches S within eleven returns,
or reaches one arithmetic region within five returns.

In that region T^6(1,A,3,B,C)=(1,A-4,3,B+4,C), with clock M+10 and four
terminal-one visits. One division by four computes the complete first
entrance to S, including the final two-return exit and its clock/count.
Thus each positive S return costs bounded binary work even when its
ordinary clock is enormous. The implemented complete six-cell counter
iterates O(M) such section returns, with an explicit cap.

At fixed M, S is a constant number of integer intervals and singletons.
Splitting interval coordinates modulo four gives a finite symbolic
construction of a bounded piecewise interval-isometry map with affine
clock and observation weights. The pointwise return and universal proof
are implemented; the whole interval compiler and affine-weight orbit
counter are not yet implemented or claimed as a fast complete solver.

The [audit](../../results/six-cell-arithmetic-section.json) checks every period
and terminal count on 53116 complete cycles (1947792 states, masses
0..30), plus all 232841 nontrivial head-one first passages. Reference
work is 1947792 sweeps and 9738960 gates. Large controls cover all 741
symbolic boxes and four first returns with 2000-bit elapsed clocks;
independent seven-return decompositions use 796 gates. All 26 related
tests and eleven source hashes pass. The audit selects cycle sources
by one ordered composition pass, avoiding repeated whole-set minimum
scans while preserving the same representatives and coverage.

The next concrete step is the affine-weight extension of interval orbit
counting and an actual compiler, paying for both. This is a different
input representation from the previously excluded full-domain orders.
It remains fixed-width; extending the section reduction as width grows
is still necessary for the canonical objective.

## Constructive detour: complete five-cell arithmetic dynamics

The [five-cell classification](../../five-cell-dynamics.md) now closes the
whole arbitrary-mass domain. Its head-one map is E_4(id x A_3) at
positive first tail coordinate, with an ordinary three-cell boundary.
The other unbounded section cycles are an independent two-cycle/pair
product and the already solved modular quadratic family. Every remaining
section cycle has length in {1,2,3,4,6} and physical period at most M+9.

An exact 73-box symbolic certificate proves coverage of the unbounded
domain, the six-return constructor bound and the linear clock bound.
The full solver supplies period, canonical orbit address, long powers
and terminal-one counts in polynomial work in binary mass/time. For
M>=7, exactly M^2+M-19 states have period above max(M+9,2M-4): the
quadratic family is the entire long-period exception. The maximum period
is its larger quadratic period for every M>=6.

The complete-shell audit covers 435897 states and 14007 cycles at
masses 0..32, with 435897 reference sweeps and 1743588 reference gates.
It checks every address, state and prefix count, as well as both census
claims. Another 77 controls reach 1004-bit mass and 5001-bit time; their
independent local replay uses 9933 sweeps and 39732 gates. Constructors
use at most six section returns. All 21 related tests and nine source
hashes pass; full construction/query work is separately recorded in
[the saved audit](../../results/five-cell-dynamics.json).

This is a positive classification beyond the former isolated family,
and a useful solved base for induced maps. It does not remove the width
dependence. A next constructive step should identify a reusable return
family in higher width, rather than infer general closure from this
finite-width success. The canonical subexponential objective remains open.

## Previous result: closed boundary returns and quadratic clock inversion

The [complete four-cell classification](../../four-cell-dynamics.md) handles
every nonnegative word of width at most four at binary mass and time.
After leading zeroes and the head-one normalization, all section cycles
have at most four states except one directly encoded two-cell cycle.
The boundary pieces reduce to two-coordinate swaps with explicit weights;
the interior is the previous three-coordinate rotation chamber. Exact
membership, phase, powers and terminal-one counts require no mass-sized
orbit. The full period census gives, for M>=4,

    K_4(M)=3 floor(M/2)+5
            +(binom(M-3,2)+2[3 divides M-5])/3.

The [five-cell continuation](../../quadratic-five-cell.md) goes beyond that
bounded section list. For P(a,b)=(1,1,a,1,b), a>=2,b>=0, the first
return has the following exact endpoint and physical clock:

    b>=2:       (a,b)->(a+2,b-2), clock a+b+7;
    b=1:        (a,1)->(2,a-1),   clock 2a+13;
    b=0,a>=3:   (a,0)->(3,a-3),   clock a+3;
    (a,b)=(2,0): fixed section point, clock 11.

These take respectively 4,6,2,4 head-one returns, all proved first
returns with exact terminal-one readout. Put s=a+b=M-3, q=s-1 and
j=a-2. Except for the explicit s=2 case, the induced map is j->j+2
mod q. Its usual clock is s+7, with corrections s+4 at q-2 and -4
at q-1. Counts of visits to these residues are closed arithmetic
expressions, so O(log M) clock queries locate a binary time inside a
P excursion. That remaining excursion needs at most six bounded-work
head-one transitions. This is a nonliteral clock construction, not a
numeric motif search or a table of all q endpoints.

At odd M>=5 its unique cycle has period M^2+M-19. At even M>=6 the
even-a and odd-a cycles have periods (M^2+2M-14)/2 and (M^2-24)/2.
Their union always has M^2+M-19 ordinary states and 4(M-4) head-one
states, but the algorithm constructs neither collection. Terminal-one
counts use at most four exceptional residues and exact within-excursion
prefixes. A bounded six-return membership test supplies a canonical
orbit key and time coordinate for arbitrary states in this union.

The audit checks 101269 states and 3696 cycles through width four,
6399 first-return paths, 144 complete five-cell cycles at masses 5..100,
22686 five-cell addresses, 432 partial count queries and 20223 complete
mass-shell membership decisions. The independent macro and cycle
references use 566436 and 341536 ordinary sweeps. Three large five-cell
controls have 1001-bit masses, 5001-bit times and up to 2001-bit periods.
Including five four-cell controls, their constructors use 1196 local
gates, 24038 clock queries and 48157 residue queries. Their three
1000-sweep validation intervals are separately charged. All ten source
hashes verify and all 69 related tests pass.

This partially answers the preceding boundary question: a bounded
section list fails at width five, but an arithmetic return description
can replace it on a proved family. It does not give an unbounded-width
canonical algorithm. The five-cell family's M=5 case is the foreign
period-eleven cycle, not the canonical period-thirteen cycle. A next
extension must close a family as width grows, including the construction
and inversion of its clock; more fixed-width catalogues alone do not
meet the main counting objective. Keep the two solvers as exact base
cases and tests for such a reduction.

## Previous result: a solved rotation chamber and full-shell cycle asymptotics

The [rotation-chamber theorem](../../rotation-chamber.md) supplies a new exact
power and membership regime, with no supplied component cycles. At width
N=r+1, the head-one section (1,z) has first return clock z_0+1. On

    z_0,...,z_(r-2)>=r-1, z_(r-1)>=0,

the shifted word u=(z_0-r+1,...,z_(r-2)-r+1,z_(r-1)) rotates left,
with clock r+u_0. If its least rotational period is d, its primitive
ordinary period is (d/r)(M+2r-2). Saturated injection locates an arbitrary
state in this union of cycles; a canonical necklace and weighted phase
then give exact orbit membership, least connecting times and long powers
in polynomial work in width, binary mass and supplied time. An explicit
four-candidate formula per excursion gives terminal-one counts too.

Reflection becomes reversal of u. Nonnegative necklace formulas give
the complete period census, and the number of preserved cycles is
binom(floor(S/2)+floor(r/2),floor(r/2)), where S=M-1-(r-1)^2.
The complement in the full head-one section has only O_r(M^(r-2))
states. Induction through leading zeroes proves the new full-shell
asymptotic K_N(M)=M^(N-2)/(N-1)!+O_N(M^(N-3)) for fixed N>=3.
A proportion 1-O_N(1/M) of all states has period M+2N-4. An explicit
finite density bound gives convergence uniformly when M/N^3 tends to
infinity. The earlier
reflection formulas then show that for each fixed N>=4, the fraction
of all cycles preserved by D tends to zero.

This does not resolve canonical counting. The chamber needs
M>=1+(N-2)^2, so it is empty at M=N for N>=4. Moreover, at N>=5 each
three consecutive states includes terminal occupancy at least two;
these cycles cannot provide a long inactive-cut clock. The earlier
variable-mass root affine branches and guarded loops were already
handled in weighted-return-variants.md and were not rediscovered here
as a new result. This chamber is a separate invariant union of cycles.

The new audit checks 6434 section words, 50043 chamber states, 2966
partial terminal-count queries, 49525 three-state boundary windows,
and all 26312 states / 1804 cycles in 64 small unrestricted mass shells.
Large controls use widths 9,33,65, 1001-bit entries and duration 10^1200,
with only 40248 charged constructor gates across those controls; their
3000 independent reference sweeps are charged separately. Six source
hashes verify. Numerical density rows illustrate the proved asymptotic,
rather than supplying its proof.

Retain this as a solved subsystem. A useful next boundary question is
whether the exceptional return states, each having a bounded coordinate,
admit a closed smaller map with a manageable tag and exact clock.
Deleting that coordinate by itself is only an encoding; it is not a
proved dynamical reduction. The canonical endpoint/clock problem remains
the acceptance criterion for any proposed extension.

## Previous result: binary-mass retiming and exact mass-shell reflection counts

The [creation-based retiming algorithm](../../binary-mass-retiming.md) removes
the mass-proportional cost of the particle diagonal. The proved identity
D(a,z)=J^a(0,Dz), combined with saturation after at most N-1 injections,
gives a right-to-left constructor with exactly

    sum_i (N-i-1) min(x_i,N-i-1)

local gates when total mass exceeds one. Its bit cost is
O(N^3 log(M+2)) on unrestricted words and O(N^2 log(N+2)) on Catalan
words. It computes D, not a long ordinary power. The existing family
counter exposes it as `retiming_method='creation'` while retaining the
diagonal reference. At width 69 total gate work drops from 34042570 to
32800022, with unchanged family-step count and exact output. This is a
measured evaluation saving, not an asymptotic canonical counting bound.

The [mass-shell fixed-point theorem](../../mass-shell-reflections.md) extends
the fixed-state constructors beyond Catalan/parked domains. For width N
and mass M, a positive-head D-fixed state of head a reduces to an
AD-fixed residual of width N-2 and mass M-2a+1. When a>N-1, subtract
a-N+1 from both ends first, so the number of coordinate operations
does not grow with a. H-fixed positive heads are L-images of D-fixed
words at mass M-1.

Writing f_N,h_N for their mass generating functions gives

    F_N=F_(N-1)+t/(1-t^2) H_(N-2),
    H_N=H_(N-1)+t F_N.

Their joint width/mass generating function is rational. In particular,

    f_N(2k)=sum_j binom(k,j)binom(N-1,2j),
    f_N(2k+1)=h_N(2k+1)=sum_j binom(k,j)binom(N,2j+1),
    h_N(2k)-f_N(2k)=2 sum_j binom(k-1,j)binom(N-1,2j+1).

The last formula is for k>=1. These are positive sums, with only
O(min(N,M)+1) terms. Exact rank/unrank uses binary search on cumulative
head counts, not a scan through all masses. The number of D-preserved
ordinary cycles is (f+h)/2. Total cycle parity and the full mass-shell
sweep sign simplify further to bitwise AND formulas; this is a different
domain from the earlier Catalan power-of-two sign theorem.

The audit checks 100947 words, 6830 fixed ranks, 5249 complete small
cycles, 20 large counts, 36 supplied huge-mass ranks, and six independently
recomputed canonical pulse counts. The largest count has 48750 bits.
All ten current source hashes verify. The older default family audit
belongs to its earlier source revision; the new audit validates both
current counter methods and their separate ledgers.

Keep the new mass-uniform constructors as tools. They do not select the
root's reflection endpoint or compute the clock to it. Enumerating the
fixed sets would give back their potentially large count. The unresolved
counting step still requires a nonliteral rule for the interacting
boundary/path, possibly using these algebraic coordinates without
expanding the candidate set. The product and payload classifications
already cover their respective independent/single-payload cases; do not
rediscover them as substitutes for that missing interaction rule.

## Previous result: exact endpoint pairing on independent products

The [product reflection theorem](../../reflection-products.md) gives a closed
endpoint-and-clock construction for certified independent blocks. If
block i has period p_i, width m_i, and local D-phase c_i, its product
phase evolves by u_i->u_i+1 and reflection acts by

    u_i -> c_i + sum_(j<i) m_j - u_i  (mod p_i).

The preceding mass shift is necessary; independently reversible blocks
can yield a product with no reversible cycles. Let e count the even
periods. The number of reversible product cycles is one if e=0, zero
if the even-period shifts have mixed parity, and 2^(e-1) otherwise.
All other cycles are exchanged in pairs. This is an explicit calculation
of fixed cosets under affine negation in the quotient of a finite
product of cyclic groups by diagonal translation.

For even product period L, endpoint pairing toggles exactly the binary
choices belonging to components with maximal 2-adic period valuation.
Fixing one such bit to zero ranks the cycles without enumeration. The
other endpoint is L/2 sweeps away. For odd L, the unique reversible
cycle connects a D-fixed endpoint to an H-fixed endpoint in (L-1)/2
sweeps. Generalized CRT also gives exact product-state membership and
the least connecting time; last-block prefix sums give terminal visits.

The implementation validates every supplied component cycle, reflection
phase and permanent cut. It does not assume a free period oracle. The
audit covers 1216 small arithmetic products (37338 states), 1600 actual
Snaperz product states, and a fully charged long-clock construction.
That width-240, mass-215 forest stores 3624 component states and pairs
endpoints 835249653664826400 sweeps apart, with 129730265356451760
terminal-one visits, without replaying the product orbit. Its 2048
reversible cycles sit among 1526005039104000 total cycles.

This solves the proposed endpoint question on a restricted closed class.
It does not apply to the canonical orbit: a permanent proper cut preserves
prefix mass and excludes the root. The inert-cut theorem already shows
that simply replacing the cut by a literal finite-wait calculation keeps
the hard waiting cost. A canonical extension therefore needs a new
coupled boundary transformation with a nonliteral stopping-time rule,
not another least-common-multiple or phase-coincidence calculation.
Keep the product construction as a solved building block and a test
case for future interaction rules. Mathematical detours remain welcome.

## New aggregate invariant: binary-width family cycle and clock parities

The [family parity theorem](../../family-cycle-parity.md) extends the previously
proved ordinary sweep sign, rather than rediscovering it as a new result.
For n>=2, write alpha,beta,gamma for the power-of-two indicators of
n,n+1,n+2. Then the complete F_(d,q) cycle count satisfies

    K = q alpha+d beta+gamma (mod 2).

The parity of even-step cycles is K+beta. The parity of cycles with
odd total head+d+q weight is gamma+(d+q-1)beta, and the determinant
of the clock-signed family permutation is (-1)^(q(alpha+beta)). The
last expression is independent of d. Negative parameters are allowed
algebraically, with a formal weight rather than a physical duration.
Width one is handled separately.

The proof uses the old contraction sign and the leading-one tower:
sum head=C_(n+1)-C_n and the EP-cycle count equals the A_(n+1)-cycle
count. The resulting bit queries take O(input bit length), without
building Catalan numbers. The reflection census independently gives the
same total-cycle parity because unpreserved cycles occur in pairs.

The audit checks 130 complete small family permutations, 308269 state
visits, all five canonical parameter families plus signed/large controls,
and 1600 independent fixed-count congruences through width 400. These
are global consistency checks, not canonical cycle or clock selectors.
The two new constructions have twelve dedicated tests, all 39 related
tests pass, and both saved audits' source hashes verify.

## Previous result: polynomial reflection coordinates and their interval obstruction

The [full reflection-pair construction](../../reflection-order.md) now extends
the endpoint recursion to every Catalan state. Write
X_(a,b)(z)=(a,J^(b-1)(0,z)), where a is the head and b the initial
positive-run length. Then D swaps a,b and acts by AD on z. Its interior
sweep rule is the old tower, so this identity is not a new return reduction.

Choose a representative for every nontrivial D-pair recursively, using
the first nonfixed block of a forest to choose its side. Place fixed
states first and the two pair halves in opposite orders. The resulting
polynomial rank/unrank map makes D identity on one interval and a single
reflection on the rest. No orbit discovery or full-state table is used.
This order is outside the previously excluded contiguous tower orders.

Two versions of the unconstrained-block ordering were tested and proved
insufficient for explicit interval counting:

* With ordinary lex fallback, x(v)=(1,2,0)||A v embeds the full old
  lexicographic H action between two contiguous rank blocks. Thus both
  H and A require Theta(C_n) interval-isometry pieces.
* With recursive D-normal fallback, two H-fixed four-cell seeds create
  a bad rank adjacency in every odd phase. Nesting them through fixed
  forests gives at least 1+g(n-11,1,1) pieces for H at odd n>=11.
  The lower bound has exponential limsup growth at least 2 sqrt(2).

The second argument uses just cycles of lengths three and six and
polynomial witness constructors. The lower bounds do not assume the
canonical period grows exponentially. They also force exponentially many
partial interval pairings that directly represent H's nontrivial edges.
Other normalizing orders, other generators, auxiliary states, implicit
algorithms and restrictions to the canonical orbit are outside their scope.

The independent audit covers 237140 state/phase/order cases through width
ten, 197 lex and 463 recursive witnesses, 18 large witnesses through width
201, and 64 supplied full-domain ranks through width 200. All eight source
hashes verify and all 37 related tests pass. These experiments support
the implementation; the uniform
bounds follow from the displayed embeddings and the six-row seed proof.

Stop optimizing explicit interval lists in these two orders. Keep the
full-domain constructors as a tool. A further constructive attempt should
act on the recursive two-involution graph directly: identify which fixed
endpoint is paired with a supplied one, and compute the intervening clock,
without expanding the path. An endpoint count or a fast supplied-rank
decoder alone does not meet that target. If that does not produce an
actual closed transformation, take a mathematical detour rather than
continuing to tune coordinate orders or enlarge finite screens.

## Previous structure: recursive reflection endpoints and an exact cycle census

The [fixed-point recursion](../../reflection-fixed-points.md) completes the
endpoint-construction part of the previous proposal, but does not select
the canonical endpoint or compute its clock. D exchanges head mass and
initial positive-run length. On positive-head words L and J=A L commute,
so K=LJ commutes with D. Peeling K from a D-fixed state with head a>=2
reduces it to (1,0,z), where z is an AD-fixed parked forest of mass
n-2a+1 and 2a-3 separators. Conversely every such forest reconstructs a
unique fixed state. H=A^-1 D has an even simpler construction: remove
one head unit to obtain a D-fixed forest with one separator.

For f_n=|Fix(D)|, h_n=|Fix(H)| and g(M,k,s) the fixed-forest count at
phase s, the proved recursions are

    h_n=g(n-1,1,0),
    f_n=sum_(a>=2) g(n-2a+1,2a-3,1),  n>=2,
    g(M,k,s)=sum_j b(j,s) g(M-j,k-1,s+j).

Here b(j,s) chooses f_j or h_j by phase parity. Phase advances with
preceding mass. These yield polynomial-time fixed-point membership,
counting, ranking and unranking, with literal phase powers charged.
Their algebraic generating functions follow from a quartic:

    t(1-2U+2U^2)^2=U(1-U)(1-2U)^2,    U(0)=0.

The even part of F is 1+2U(x^2)^2/(1-2U(x^2)) and its odd part is
U(x^2)/x. H differs from F by 2U(x^2). Exact coefficient extraction
uses O(n^2) integer operations. Independent forest tables agree through
width 200, and counts through width 1000 have been computed exactly.

Both endpoint types are covered. C_d-fixed states are fixed forests
under their head. The edge involution satisfies
F_(d,q) C_d=P^d A^q D P^-d. Consequently the number of family cycles
preserved by C_d is

    (|Fix(C_d)|+|Fix(A^q D)|)/2.

It depends only on d and q modulo two. This is a count of path components
in the graph of the two involutions; it does not give their lengths or
weights, identify which other endpoint is paired with the root, or count
all F cycles (some are exchanged in pairs by the reversor).

The candidate sets have exponential growth rate 2 sqrt(2), proved from
the generating functions. At the actual residual width 34, C_31 has
22580402265772 fixed states, and F_(31,435) has 14720822736828 preserved
cycles. The canonical cycle has only 936 states. Its known half-lap
endpoint has rank 9474616509235 in the new ordering; unranking that
supplied number is easy, but it was obtained after the charged traversal.
Do not enumerate these candidates or treat their ranks as a clock oracle.

Eight new tests and twenty-eight related tests pass. The audit covers
118570 state/phase cases, 17577 deficient words, 72 full small family
instances (6251 cycles), 36 supplied-rank queries through width 200, and
six known canonical endpoints. All nine source hashes verify.

The follow-up above extends head/run peeling beyond fixed states and
constructs an order normalizing either chosen reflection. It also proves
that two natural versions leave the other reflection exponentially
fragmented. A common implicit description of their paths, carrying the
clock, remains unresolved; the endpoint recursion alone does not supply it.

## Previous transformation: family reversal and exact half-lap counting

The [family reversal theorem](../../family-reversal.md) supplies a parameter-
dependent involution for the entire induced family. On a nonnegative
word of width N and mass M, retiming reads rank m at inverse time m-1,
using M-1 sweeps rather than N-1. Crossing times prove this is still an
involution. A particle causality argument then proves D J=L D and
D L=J D, where L adds one unit at the head and J=A L. Consequently
D(a,z)=J^a(0,Dz)=E B(a,z), with B(a,z)=(a,Dz).

The algebra gives C_d=P^d B, C_d^2=id and C_d F_(d,q) C_d=F_(d,q)^-1
for every integer d,q. C_d fixes the canonical root and head. This is
outside the earlier no-common-reversor theorem: D reverses A and E,
but conjugating P introduces exchange factors. C_d depends on d;
there is still no simultaneous reversal of the primitives A and P.

Every zero-prefix section is invariant. After removing r zeros and
conjugating by P^r, the restricted reversor is C_(d+2r). If x returns
to y in tau family steps with weight L, the reversed return goes from
C_d y to C_d x in the same tau steps with weight L+head(y)-head(x).
Thus 2L+head(y)-head(x) and the normalized clock-derived q_eff are
invariant on reversed edges. This does not fix the known counterexamples
to representing the endpoint by F_(d+2r,q_eff).

There is a concrete counting algorithm. After family step s, test whether
C_d x_s is x_(s-1) or x_s. The first match determines the primitive family
period as 2s-1 or 2s, respectively. With elapsed weight H, full physical
period is 2H-(m+d+q) or 2H+head(x_s)-m. When even, its midpoint lies at
most (m+d+q)/2 ordinary inverse sweeps behind the decoded stopping state.
Hence the complete physical pulse count needs only ceil(K/2) family
steps and a short rewind, with no long midpoint replay.

At width 50, the counter executes 468 family steps and rewinds 15 sweeps;
all construction and readout gates total 8144840 versus 21735390 for
the previous complete family counter (its period pass alone used
14485077). At width 69 the counts are 34042570 versus 58426306 gates.
This is not a uniform speedup: each C_d costs O(m^2+|d|m), and all powers
are literal and charged. No bound on K has improved asymptotically.

Seven new tests and twenty related tests pass. The saved audit checks
8007 arbitrary-mass sources, 20550 complete finite permutation cases,
576 paired section returns, 7500 padding commutations and ten independent
canonical counts, requiring 1769810 ordinary verification sweeps. All
seven current source hashes verify. The old pytest arithmetic suite is
unavailable in the default interpreter; it is not reported as passed.

The next substantive question is whether a root-to-reflection-endpoint
computation can be recursively constructed, preserving its clock and
canonical membership, without traversing that half-orbit. Finding an
arbitrary fixed point of C_d is insufficient: other cycles also have
fixed points. Preserve the new involution and clock law as constraints
on transformations. End-zero padding commutes with C_d, so reversing
the previously solved negative-q padding family only inverts that same
identity; it does not convert the hard positive q=435 instance to it.

## Completed bulk detour: exact powers with a proved average-work bound

The [bulk power theorem](../../bulk-power.md) supplies a positive algorithmic
consequence of the stationary renewal forest. Generate a typical cell's
pointed component, then stop at the requested time T or at its first
source return. A discovered lap is aggregated arithmetically, with only
the residual prefix replayed. The endpoint value and occupancy-one count
are exact; there is no component-size cutoff and no supplied period.

For width M the constructor uses at most 2 min(T,p) sweeps, with p<=C_M.
Under the typical-cell width law, putting lambda=4q(1-q) gives

    E[M^r * sweeps] <= 2(1-2q) sum_(m>=1) m^r lambda^m min(T,4^m).

The implemented bound includes the entire geometric tail and uses exact
rational arithmetic. If 16q(1-q)<1, the expected sweep bit work is bounded
uniformly in T, leaving O(log(T+2)) expected total bit work for binary
division, count multiplication and output. For every other fixed q<1/2,
the bound is still sublinear in T: with alpha=log_4(16q(1-q))<1 it is
O_q(log(T+2)+T^alpha log^2(T+2)); the equality threshold has a polylog
bound. This is a sufficient bound, not a claimed runtime phase transition.

The renewal theorem also implies zero metric entropy and rational pure
point spectrum throughout the subcritical range. Since every finite
Catalan block occurs infinitely often almost surely, the full orbit
closure is conjugate to addition by one on the inverse limit of cyclic
groups with moduli L_k, the lcm of all cycle periods through width k.
The L_k are unbounded, so the infinite state is almost surely aperiodic
despite periodicity in every finite window. The group is independent of
q in (0,1/2); its identification with all profinite integers is now
proved by the [universal odometer theorem](../../universal-odometer.md).

Six dedicated tests pass; the combined suite has sixteen tests. The audit
checks 121256 queries on all 17577 small pointed sources, 36 exact partial
ensemble sums, 105 full-tail rational bounds, and 1930 uncapped samples.
A width-6776 sampled block is retained. A cold canonical width-50 control
still needs all 439822 discovery sweeps, then 131705 replay sweeps.

The scope is essential: the algorithm generates the random component or
receives it as input. It does not certify global record separators by
finite reads of an arbitrary external infinite line. Conditioning on one
canonical width-n root removes the size-distribution averaging. Neither
zero entropy nor the adding-machine representation bounds p_n. Close
this detour and return to the missing canonical return reduction; use
the random bulk algorithm as a positive control, not a replacement goal.

## Previous transformation: crossing-time duality and particle reflection

The [crossing theorem](../../crossing-duality.md) makes the monotone-clock
interpretation exact. For x_t=I^t x and prefix masses S_i, put
Q_i(t)=t+1-S_i(x_t). Each Q_i only holds, increments, or jumps to its
left neighbour. Its first-passage times T_i(k) have differences forming
a Catalan state Y(k), and the local crossing recurrence proves

    Y(k+1)=A Y(k),
    T_i(k)=k-1+S_i(A^(k-1)D x).

The source transformation D uses only n-1 inverse sweeps: particle m
is read at time m-1. It is an involution with D I=A D and D R=O.
Consequently every canonical particle has its own exact reflection law

    r_m(A^t R_n)=r_m(A^(n-m-t)R_n).

The m=n case recovers the known height symmetry. Reversibility itself
is prior work; this construction exposes the first-passage clock and
the reflection phases of all ordered particles. Dual cycles preserve
each particle's marginal position distribution but can be distinct;
two explicit disjoint three-cycles at width eight demonstrate this.

A supplied valid interval z=I^T x with terminal count V transforms to
Dx -> Dz under A in exactly T sweeps, with count V+B(z)-B(x), where
B is the first n-1 inverse terminal observations. The two boundary
counts are obtained during the same O(n^2) retiming construction.
This is an exact endpoint/time/parity transformation, but it reduces
neither width nor duration and does not verify supplied reachability.

Seven dedicated tests pass, and nineteen related tests pass. The audit
checks 1084165 first-passage coordinates from all 6917 Catalan sources
through width nine, 10266 intervals (2486 nonzero boundary corrections),
all cycles on 23713 states through width ten, and 29096329 particle
reflections along 643867 literal canonical sweeps. A width-1000 silent
three-cycle supplies exact crossings of level 10^120+173 after its
short period is independently certified. It is a noncanonical control.

The next reduction must use additional structure of the actual crossing
table. Merely replacing states by passage times reproduces the original
sweep, with k-1 still a long power. A useful continuation needs a proved
spatial restriction or induced family that closes on smaller queries;
the passage-time representation alone has now been fully accounted for.

## Completed detour: the canonical ramp forces exponential convex survivors

The [ramp simplex theorem](../../canonical-ramp-simplex.md) gives an unconditional
2^floor(n/3) survivor bound for every convex region containing the canonical
orbit. Its vertices are actual I^j R_n states for j<=floor(n/3), constructed
in O(n^2) gates. They have triangular support with diagonal n-j. Backward
rounding gives an injective map from bit words into integer convex
combinations, with polynomial certificate and decoding cost. This does
not rely on exponential growth of p_n.

At even widths, rounding to odd coordinates retains 2^(2 floor(n/10))
points in native sector S1. At least half have chi=1 for n>=10, proving
exponentially many false positives even after the sector test. The chi
filter removes that half. There is no theorem here about survivors of
the full existing nonconvex filter chain or the erasure-core invariant.

The rejected starting proposal matters: (1^j,n-j,0...) is not the inverse
ramp. Its lecture hall geometry cannot establish a canonical bound.
The actual proof uses the dynamically constructed triangular vertices;
the width-four counterexample is retained as a regression check.

Six dedicated tests pass. The audit verifies 27300 complete-family
certificates, all 290511 Catalan states through width twelve, and six
certificates at width 1000 representing families of sizes 2^333 and
2^200 without enumerating them. Construction and dense verification
work are reported separately. This is a scoped lower bound for convex
filter-and-enumerate, not a lower bound for all period algorithms.

Close this detour rather than optimizing the exponent or tuning further
convex filters. Resume the boundary-activity problem below: a useful
next transformation must compute an exact ordered interval, its endpoint,
elapsed sweeps and terminal-one parity, with the construction work paid.
Parking heights supply net currents; geometric certificates supply
membership exclusions. Neither supplies the missing elapsed clock.

## Previous connection: an abelian parking potential with exact boundary drive

The [parking-current theorem](../../ring-parking.md) is valid on every ring
mass shell M<=N. Park particles by retaining one per site and sending
surplus clockwise. The stable output P and legal firing vector u are
computed by one minimum-cut scan and one queue pass. The Snaperz ring
step satisfies

    P(Fx)=P(x),   u(Fx)=u(x)-f(x)-[x=O_N]1.

This is a genuine abelian object related to the dynamics, rather than
the previously rejected attempt to make the scheduled Snaperz events
themselves commute. The critical u is the normalized cyclic height.
The unnormalized update copies u_i, copies u_(i-1), or adds one to u_i.
Its minimum is preserved unless x is all ones. Over any valid interval,
the current equals the odometer endpoint difference minus the number
of all-one source times. All nontrivial critical periodic orbits have
zero edge current; any finite critical stationary measure has mean
current -mu({O_N}). The uniform-initial limiting mean is therefore
-|basin(O_N)|/binom(2N-1,N-1), now exactly evaluable at every width not
divisible by 32 using the complete existing base catalogue.

For ordinary Catalan dynamics, the same height update is used with the
last height pinned to zero. Its pinning amount is exactly the terminal
bit, so the boundary and the section-parity observable remain explicit.
This supplies a full-domain identity, including the canonical states,
but still no long-time composition of the pinning events.

The audit checks 250952 states, 35152 legal parking schedules, all 3510
critical cycles through width ten, and 643837 complete canonical sweeps
through selected widths up to fifty. All 49 related tests pass. The
canonical run is charged literal verification, not an accelerated counter.

The important limit is now exact: the parking process uses at most
M(M-1)/2 firings, while its odometer measures net transport rather than
Snaperz activity. Every nontrivial critical lap has identical zero net
current, as do all multiples of that lap. Thus this connection alone
cannot select the primitive elapsed clock. A successor needs a closed
description of the nonnegative activity or the boundary-drive events;
another net-current calculation is insufficient.

An intervening binary first-return proposal also failed exactly: for
x=(2,1,0,1), the first binary-height return is x after three ring steps;
the proposed affine rule 1 XOR h_i XOR h_(i-1) predicts (0,2,0,2).
This is a counterexample to that formula only.

## Previous detour: exact labelled transport and orbit membership

The [rigid-zero theorem](../../ring-transport.md) characterizes the entire
ring sector whose zero set translates left one cell per step. Zeros
must have cyclic gaps at least three, and every positive site must
have adjusted label x_i+[x_(i-1)=0]>=2. Failure has an exact witness
within N steps. Inside the sector, zeros exchange positions with
passive labels: this is a restricted labelled parallel exclusion map.

If the zero pattern has period p, the cyclic label word has period d,
and h=kp/N for k zeros, the primitive temporal period is
p*d/gcd(d,h). Endpoints, one-visit counts, parity and first visits are
computed in O(N) coordinate work with binary-time arithmetic. Exact
orbit membership matches two necklaces and solves one congruence,
including the relative phase that the separate invariants do not fix.
The label substitution supplies a closed time evaluator, the ingredient
absent from the earlier general ring and checkpoint constructions.

The full audit covers 665873 input states, 3965 primitive cycles
(counted by starting state), 48169 positive membership queries and
59144 endpoint/count queries. Six tests include negative membership
comparisons. A width-100003 query with period 10000500006 and time
10^200+12345 constructs only linear arrays. Exact sector sizes and
nonzero mean fluxes on periodic stationary measures are also proved.

The limit is structural: every nontrivial transport member has mass
at least its width. At criticality only repeated (0,1,2) occurs, and
the canonical mass-N-1 embedding never belongs. This does not improve
the canonical period algorithm. The direct boundary correction still
has no long-time composition rule. A possible later collision study
would need a new closed family that includes the ensuing zeros and
labels; merely cataloguing more transport examples cannot fill that gap.

## Previous reduction: spatial period and all-one basin powers

The [spatial-period theorem](../../ring-spatial-basin.md) proves that primitive
spatial period can only stay unchanged or halve under one ring step,
at every mass. The proof uses closed carrier cycles, whose lengths are
one or two. Its odd part is invariant for arbitrary trajectories. Thus
an all-one basin input at width N must repeat a block of width
2^v_2(N), with exactly the same collapse clock as that smaller ring.

The exact reverse compiler works modulo rotation, retaining parent
rotation and binary-jump observation vectors. Its complete width-16
basin contains 772 classes representing 12195 states, with maximum
depth 623. Membership is complete for every width not divisible by 32
and for all inputs of primitive period at most sixteen. Members support
compressed endpoints and exact last-cell-one counts at arbitrary times;
both repetition and time may be supplied in binary. Construction costs
O(m B log(D+1)) coordinate work for B classes at base width m, with all
integer costs and stored vectors explicit. No subexponential bound for
the worst-case m=N, or the canonical counter, is claimed.

Quiet-cut masks identify histories whose open-boundary evolution agrees
with the ring until collapse. The two width-16 leaf classes, at depths
451 and 623, both have empty masks. Period-doubling can only extend
above such leaves, so no larger base creates a new quiet phase. This
recovers the already established all-width first terminal return from
O_N: 1,2,6,16,436 according to the truncated 2-adic valuation of N.
It is an independent structural explanation, not a new period formula.

For B=(2110211020211110), F^303 B=O_16 with a quiet terminal cut up
to time 302. Consequently I^303(B^q||v)=O_(16q)||I^303(v) for every
positive q and Catalan suffix v. This is an exact arbitrary-suffix
inverse interval, pointing back from the saved repeated source toward
all ones. It does not calculate the opposite long forward gap. Seven
dedicated tests and all 37 related tests pass. Independent checks cover
227238 input/image period pairs, 141538 power-and-phase queries, 797 quiet
masks, and 260 arbitrary-suffix intervals at every intermediate time.
The clock agrees with ordinary sweeps at every width 1--96. Exact
queries use time 10^120 and 10^100 input copies without expansion.

The width-32 constructor is capped at 10000 rotation classes, representing
307491 physical states, with two pending classes and maximum recorded
depth 5151. Its 3691072 observation entries are charged. Stored members
have verified positive answers, but this is not a complete width-32
classification or a maximum-depth bound. Do not just enlarge this table
as the main counting task.

The precise bridge to the ordinary counter is
I_n(x)=F_n(x)+x_last(e_0-e_(n-1)) on Catalan inputs. The first correction
from O_n produces (2,1^(n-2),0), already of primitive spatial period n.
Thus the unforced spatial-period invariant does not constrain the
boundary-driven canonical system. The unresolved constructive target
is the first terminal event between these unit corrections, with the
endpoint, clock and visit parity preserved at a lower total cost.

## Previous construction: ring predecessors and binary-height exceptions

The [ring theorem](../../ring-predecessors.md) puts the inverse flux rule on
periodic boundaries. Below density one it is a permutation of cyclic
Catalan forests with invariant separators. With exactly one missing
unit it is N disjoint copies of I_(N-1), preserving both the canonical
period and terminal-one visit count. The embedded computation remains
one whole Catalan block; no width reduction is obtained for free.

For any ring state at any mass, a three-category carrier constructs all
predecessors in at most 6N gates. Its maps generate a 23-element monoid,
and there are at most three predecessors. All three occur only at the
all-one target on an even ring. A 3-by-3 pair transfer has a quadratic
characteristic factor and yields O(N)-term cycle-matching formulas for
all four indegree counts at every mass. At critical mass N, the number
without predecessors is 2^(N-1)-[N odd].

The critical exceptional targets have a particularly simple exact
test: integrate x_i-1 cyclically. Height range at least two implies one
predecessor; range one gives zero or two according as the number of
minimum positions is odd or even. Range zero is the all-one exception.
Every nonconstant binary height word occurs exactly once, giving a
second proof of the count. Height range itself is not conserved.

Seven tests check entire small functional graphs, separator invariance
under rotations and dynamics, every rotated Catalan embedding through
width nine, and arithmetic counts at masses above 10^60; all 30 related
tests pass. The independent ring audit covers 72 mass shells, 227,238
states and predecessor edges, and 33,098 certificates in each of the
critical and subcritical domains.

The binary-height section E_N has 2^N-1 states and meets every component
where merging occurs. Outside it, indegree is one, so every section
source returns; return interiors are disjoint. The remaining components
are isolated permutation cycles. The exact weighted section graph
preserves endpoint, elapsed time, and positive-time last-cell-one parity,
but its constructor still performs literal sweeps. All 8,178 section
sources through width twelve need 518,738 sweeps, independently replayed.
At width twelve the 4,095-source graph covers 360,296 physical states.
Unit-clock returns are a Boolean NOR rule on cyclic independent sets;
their count is L_N(1). Longer excursions require the integer dynamics.

The direct canonical audit makes the remaining clock issue explicit:
widths 16,21,35,50 have 6,13,5,6 binary-height checkpoints, respectively,
with largest gaps 288,467,201645,439518. At width 50 that last gap
contains nearly the whole 439822-period orbit. Every gap, endpoint,
terminal-one count and parity is saved; both forward implementations
agree over each full lap. These are ordinary canonical gaps, not the
critical-ring return clocks. The separator-free width-19 ring root
has no repetition through 100000 steps, versus canonical period 936,
so simply removing the separator is also not a counting shortcut.

Retain the exact predecessor certificate and matching formulas as
structural tools. Do not make a larger ring census or more explicit
section edges the next counting task. The unresolved construction is
an exact transformation of the long canonical gap, with a clock that
can be obtained without replaying it. This ambient model has supplied
an exact embedding and tests, not that transformation.

## Previous detour: a stationary renewal forest below density one

The [bulk renewal theorem](../../bulk-renewal.md) extends the existing permanent
separator construction to unconditioned, translation-invariant geometric
input. For q<1/2, descending records of the two-sided occupancy-minus-one
walk give finite autonomous Catalan blocks. Every fixed finite window is
periodic almost surely; the whole line need not share one period. The
time evolution is nonergodic, even though each spatial row is i.i.d.

At a separator, a specified width-m block has probability (1-q)z^m,
z=q(1-q). At a typical cell, each specified block and marked offset has
probability (1-2q)z^m. Thus its containing width has probability
(1-2q)binom(2m,m)z^m and mean 2q(1-q)/(1-2q)^2. A finite marked spine
in a geometric Galton--Watson tree samples this joint law exactly,
without shape enumeration or rejection of large blocks. Its expected
vertex work is one plus that mean. This is a generator of a component,
not a finite-read certificate for an externally supplied infinite line.

Ten tests pass. The independent audit checks 203,385 inverse cones,
77,506 cylinder coefficients, 52,731 marked-tree probability products,
and 2,200 uncapped samples, including 200 at q=49/100. The largest sampled
block there has width 9,425; 384 local trajectories are checked against
finite inverse cones and ordinary forward gates. All costs are saved.

Mass balance excludes any stationary partition into finite Catalan-plus-
zero blocks at q>=1/2: its endpoint intensity would force rho<1. This
does not prove nonperiodicity or positive entropy at criticality. The
next substantive question is the density-one bulk system, including its
periodic-boundary version with a single missing unit and its relation
to finite canonical excursions. Random subcritical training examples
can look simple because of separators; they do not settle canonical
orbit membership or the long deficit-one clocks.

## Previous detour: classifying stationary product laws in the bulk

The [infinite-line theorem](../../bulk-stationary-law.md) classifies every
invariant i.i.d. occupancy law. Positive zero probability forces a
geometric law, already from one-cell marginal stationarity; positive-only
configurations are pointwise fixed. Local fixed-mass bijections prove
sufficiency and exact independence of every output window. The geometric
mean spatial flux vanishes at every density. Two zero inputs reset the
forward carrier, giving an almost-sure finite inverse with exponential
lookback tails under the product law. Five exact tests pass.

This makes a precise connection to independence-preserving local maps
used for discrete KdV/Toda stationary laws, without claiming conjugacy or
transferring their integrability or ergodicity conclusions. The renewal
follow-up above resolves the finite-component question below density
one. Canonical counting and its long deficit-one waits remain unresolved.

## Previous exact transformation: a parity-controlled inverse defect timer

For any Catalan prefix u and m>=0,L>=3, set q=m+L and append
D=(q-1,0^m,1,0^(L-2)). With B(u)=I(u||1) and
delta=(terminal(u)+m) mod 2, the [defect-timer theorem](../../inverse-defect-timers.md)
gives I^(m+1)(u||D)=(I B^m(u)+delta e_last)||(L-delta,0^(L-1)).
The empty-prefix/unit-vector convention is explicit. There is no earlier
terminal visit. If delta=0, the first event is exactly q and its endpoint
is B^(L-1) I B^m(u)||1. If delta=1, the clock is strictly greater than q
or infinite; the implementation returns only that lower bound.

The repeated-pair section family satisfies
q((2,0)^k||1^L)=4k+2L-1, k>=1,L>=3. Its first 2k+L-1 inverse sweeps
give D_(2k,L), so the same endpoint construction applies. For n=2k+L,
the constructor uses n smaller inverse evaluations and
(n-1)(n-2)/2+2k-1 gates, versus (2n-1)(n-1) direct gates. Scalar clocks
can be queried in binary parameters. Explicit endpoints remain quadratic;
this is not a subexponential counter or a superpolynomial temporal jump.

The audit checks 14,184 arbitrary-prefix cases, 320 repeated-pair controls,
and complete canonical laps at widths 16,21,35,50. At width 50 only eight
interior queries get exact clocks (maximum 50); two deficit-one queries
have actual wait 1394. Their one-step normalizations are exactly the old
1393-sweep scalar jobs, verified against the saved sources. Counts are
of overlapping interior queries and cannot be summed as period coverage.

The attempted complete cap-four classification by known independent
three-cycle shields and single waves fails at width six: 113100 has a
primitive silent period-six cycle with no permanent proper balanced cut.
Do not extend the existing single-wave evaluator as if it classified
that whole domain. The new positive timer rule is the substantive result.

The remaining constructive target is a rule for long deficit-one/surplus
prefix computations, or a different aggregate count. Re-normalizing the
two old canonical jobs without a faster constructor is not further
progress. Retain the arbitrary-prefix endpoint identity as a proved tool.

## Previous construction: uniform labels after all minimum cases are removed

The [exception sampler](../../exceptional-return-sampling.md) samples exactly
uniformly from H_n, the targets whose inverse clock exceeds the proved
minimum for their maximal trailing-one run. Every such target has at
least three trailing ones. Proposing uniformly from that stratum and
applying the exact prefix test retains all exceptions with their correct
conditional weights. The subset v||(2,0,1,1,1) proves acceptance above
1/16. Predicate sweeps average at most two per proposal; return-tower
counting bounds the accepted clock by C_n/C_(n-5)<1024 in expectation.
Rejected proposals, source construction and return evaluation together
have expected O(n) coordinate work. This is not the canonical distribution.

An exact count formula in terms of zero-window polynomials also proves
lim |H_n|/C_(n-1) = 1/4 - sum_(k>=1) 4^(-k) Q_(0^k)(1/4).
Ten finite cones enclose this density between
3091488973/549755813888 and 3091620045/549755813888, near 0.56234 percent.
The summation error is at most 4^(-K-1). This limit concerns a bounded
predicate, not an interchange of width limits with unbounded clocks.

The audit checks all 23,714 section targets through width eleven,
including 361 exceptions, and 33,094 bridges with exact conditional
multiplicities. It constructs 432 exceptional labels through width 4,096
using 4,063 proposals and 7,235 return sweeps, all independently replayed.
Predicate and random-source costs are charged separately. No random
cap occurs; forced controls retain the correct censored/selection outputs.

The two 1,402-step canonical targets at width 50 share their final
26 cells. Their balanced 24-cell prefixes stay silent until times
1,408 and 1,412, so the existing independent-prefix rule explains their
common suffix return. This closes the matching-clock probe without a
new long-time construction. The 293,552-step wait remains unresolved.

Use these uniform exceptions for exact transformation discovery and
counterexamples; test canonical waits separately. Do not keep expanding
sample counts or classifier scores without proposing a new identity.
The next counting advance still needs an exact long-time transformation
or an aggregate computation with its construction cost bounded.

## Previous construction: exact random section labels in linear expected work

The [section sampler](../../section-return-sampling.md) uses the cycle lemma
to sample a uniform C_(n-1) prefix and append one. Its source is uniform
on S_n. Summing positive return gaps over every section-meeting cycle
gives K_n, the number of states on those cycles. Thus E[tau]=K_n/C_(n-1)
<=C_n/C_(n-1)=(4n-2)/(n+1)<4, for either forward or inverse returns.
Sampling and literal return evaluation have expected O(n) coordinate
work and O(n log(n+1)) bit work. No whole-state catalogue or period is
constructed. This is an average-case label generator, not a bound on
canonical queries or a complete pulse counter.

Appending L ones to a uniform C_(n-L) prefix samples the exact
trailing-one stratum. Its expected clock is at most C_n/C_(n-L)<4^L.
For inverse queries, L=3 removes clocks one and two by the existing
minimum-gap theorem. Fixed L keeps linear expected work. Explicit caps
produce censored records with tau>=B+1 and no exact clock/endpoint;
their probability is at most min(1,C_n/(C_(n-L)(B+1))). Do not discard
them and call the completed export unbiased.

In the Boltzmann ensemble the same tower sum gives
E[tau|B_0=1]=(1-Pr(silent))/z<=C(z)<=2. This does not imply convergence
of the finite-width means or finite expected cost for sampling a whole
critical Boltzmann state. The implementation uses fixed finite widths.

The audit exhausts all 82,499 states through width eleven, independently
checks 47,428 directed section edges and 924 censoring inequalities,
and constructs 2,432 seeded labels through width 4,096. Its raw label
work is 18,424 sweeps and 3,315,188 gates, with independent replay
charged separately. All 28 related tests pass. One unstratified
width-16 batch includes a 1,715-sweep return and has mean above four;
the theorem is an expectation, not a concentration claim.

The reflected canonical entrance U V^q (9,0^8) returns to terminal one
after eight more sweeps. A 424-gate all-copy carrier certificate and
five literal canonical checks identify this with the already known
F_(31,435) first root return at clock N+450. This closes that immediate
probe without claiming a new reduction beyond sixteen cells.

Use the sampler for exact counterexamples and transformation discovery,
with saved hard canonical cases tested separately. Uniform-domain
classification accuracy is not the success metric. The unresolved
main task remains a long canonical endpoint/clock/parity transformation
or an aggregate counter with its full construction cost bounded.

## Previous detour: a natural boundary for terminal correlations

The [correlation theorem](../../terminal-correlation-boundary.md) proves that
F_z(s)=sum_t E_z[B_0 B_t]s^t has the unit circle as a natural boundary
for every 0<z<=1/4. Each finite cycle contributes nonnegative squared
Fourier coefficients. Canonical root ramps force unbounded terminal
periods and hence unbounded frequency orders. Rational terminal words
bring entire primitive-root classes; elementary inclusion-exclusion
makes their union dense. At an atom lambda, (1-r)F_z(r conjugate(lambda))
tends to its positive mass, preventing cancellation of the singularity.

Consequently the ensemble autocorrelation admits no finite recurrence
with polynomial coefficients in time, even eventually and even over
complex coefficients. This excludes D-finite/algebraic generating
functions and finite signed weighted-automaton models of its cylinder
law. The same natural-boundary proof applies to any positive mixture
of canonical cycles alone, with uniform phase in each cycle. Constructing
those phase averages is not a supplied free operation.

The distinction of variables is essential: no theorem here says that
p_n is non-P-recursive in n. Every fixed-width or bounded-width mixture
still has rational temporal correlations. Neither a general counting
lower bound nor exponential canonical period growth has been proved.

A separate constructive certificate uses only 2m-2 root sweeps. The
m-by-m observation matrix H_ij=b_(i+j) is antitriangular with ones on
the antidiagonal. For the ensemble Gram matrix T_m=(c_|i-j|), this
gives T_m >= z^m H^*H/C(z) and lambda_min(T_m)>=z^m/(C(z)4^(m-1)).
At criticality the floor is 1/(8*16^(m-1)). No period oracle is used.

The audit exhausts all 827 cycles through width ten, checks 110 exact
correlation counts, independently reconstructs 24 canonical spectra,
and verifies root minors through width 64. Two different exact spectral
constructors agree. All 21 related tests pass. Construction work is
charged separately from finite validation.

This settles the proposed finite temporal recurrence for the ensemble;
do not keep fitting its order. It does not supply the missing long
canonical endpoint/clock/parity transformation. The counting objective
remains active, and that constructive issue remains the main target.

## Previous closed family: all three-periodic windows and unique extremizers

The [three-periodic window theorem](../../terminal-three-windows.md) closes
the single-frontier lead at every horizon. For beta_c(t)=1-[t+c=0 mod 3]
and k observations, put h=[k=c+1 mod 3]. The unique inverse-cone suffix
has deficit h. Its polynomial is Q=z^k if h=0, or z^(k-1)(1-z) if h=1.
Thus its count at width n is C_(n-k) or C_(n-k+1)-C_(n-k), respectively.
No suffix enumeration is needed by the closed queries.

Nine carrier templates, with blocks 120 and 201, prove uniqueness of
every accepted frontier. Each bulk returns the carrier unchanged;
all other legal next occupancies give the wrong terminal bit. The
certificate uses 93 local gate checks and 18 word identities. For
single-power words UA^qV and XB^qY, equality at q=0,1 proves equality
for every q by cancellation to AP=PB. This supplies an actual all-q
certificate, not an enlarged finite pattern fit.

The complete interval family is I^(k-1)(u||T) -> u||T, where T is the
balanced part of the unique suffix. For h=0 the Catalan prefix u is
arbitrary. For h=1 it is empty or ends in zero. Clock k-1 and the
post-sweep terminal count k-1-floor((k-1+c)/3) are explicit. Source
construction is still literal and charged. These windows have duration
at most n; they do not skip an unknown long canonical clock.

Across the three phases, the number matching at least k>=2 observations
is C_(n-k+1)+C_(n-k). At k=n+1 this is one, identifying the old erodible
sharp witness x_n as the unique extremizer among all Catalan states.
The other three nonconstant phases contain forbidden 1001 by length
six. Including those phases adds exactly one extremizer at n=2 and n=4,
namely (2,0) and (3,1,0,0); all other positive widths have just x_n.

For the Boltzmann ensemble, the two-one matching-length tail is
Pr(L>=k)=z^(k-1)(1+z), k>=2. Conditional on the first two matching bits,
the additional run is geometric with continuation probability z.
At criticality the tail is 5/4^k and the mean is 17/12. These are
full-domain probabilities, with no canonical-frequency assertion.

The audit checks all 23714 Catalan states through width ten, including
empty, and 2064 prefix intervals. It charges 274667 independent scalar
sweeps and 2371856 gates for the domains; interval construction and
verification each cost 11352 sweeps and 134354 gates. A symbolic width
10^100+17 query agrees with the older diagonal endpoint and count.

This structural branch is complete. Do not keep extending the small
window catalogue or treating these linear-duration intervals as an
asymptotic canonical accelerator. Retain the carrier-template and
word-cancellation certificates for broader transformation searches.
The next main advance must still construct a useful long temporal
macro on canonical-derived jobs, with endpoint, clock, parity, and
construction costs included. The global counting goal remains unmet.

## Previous theorem: Catalan Boltzmann terminal law and an incremental compiler

The [Boltzmann-law theorem](../../terminal-boltzmann-law.md) proves the
polynomial cancellation at every horizon: after adding the silent empty
state, N_w(z)=C(z)Q_w(z). The critical suffix walk is the limit of a
positive-drift geometric walk conditioned to survive. Its last exits
decompose it into independent Catalan blocks separated by permanent
zeros. The last block has probability z^|x|/C(z), and its terminal
history is unaffected by the earlier blocks. This identifies the
entire ensemble cylinder law, not merely its observed coefficients.

Each deficit-h suffix has Boltzmann probability z^mass D_h(z), where
D_h=sum_j (-1)^j binom(h+1-j,j) z^j is the signed matching generating
polynomial of a path. Hence Q_w is an explicit sum of these polynomials
over accepted inverse cones. No positive-width correction is necessary.

At criticality, the uniform-large-width terminal law is exactly the
mixture Pr(x)=4^(-|x|)/2 over finite Catalan states, including empty.
It is concentrated on periodic histories, has atoms at least 1/2 on
constant zero and 1/8 on constant one, is nonergodic, and has entropy
rate zero. Its k-bit entropy is at most 3 k^(2/3)+5. The sampled width
has exact tail binom(2m+2,m+1)/4^(m+1) and infinite expectation; do not
replace the polynomial-work cone sampler with explicit whole-state
sampling at criticality.

Canonical gaps 2n-2 prove unbounded primitive periods among the mixture's
positive-weight components. This excludes finite-order Markov laws and
every finite-state homogeneous HMM for this exact ensemble law. The
subsequent natural-boundary theorem above also excludes signed finite
linear models and polynomial-coefficient temporal recurrences. Neither
result bounds general period algorithms or growing-state models. Finite
window convergence also does not imply convergence of finite-width
period distributions or permit swapping width and time limits.

The new compiler grows a temporal inverse frontier once per ballot-tree
node. Its exact all-word gate count is sum_(j=1..k)(j-1)C_(j+1), compared
with k(k-1)C_(k+1)/2 plus small-width work previously. At k=10 it uses
708888 gates, 82498 frontier attempts, and 2502 coefficient updates;
old inverse gates total 3116628. Word-target pruning is exact and capped,
but the worst-case tree is still exponential. Q_01=Q_10=z^2 while their
zero extensions differ, so the current polynomial alone cannot close
an extension recursion even when its full coefficients are retained.

The audit independently checks 22506 word counts on all 23714 Catalan
states through width ten, including empty; 20748 suffix cases using a
separate infinite-forest recursion at three rational parameters; and
canonical finite gaps through width 64. It charges all physical, forest,
compiler, and query work separately. This is concrete progress on the
permitted structural detour, not completion of the counting objective.

The accepted-frontier structure of long three-periodic words is now
classified above. The general closed polynomial evolution and an
ordinary canonical temporal jump remain open.

## Previous detour: finite inverse cones, Catalan counts, and a random walk

The [terminal-window theorem](../../terminal-window-counts.md) counts every
fixed k-bit terminal word at all widths. An inverse sweep propagates
information right by at most one cell, so the observation depends on
the last k initial cells. Exactly C_(k+1) ballot suffixes cover every
possible cone. Completing a suffix of deficit h uses the explicit
ballot coefficient [z^(n-k-1)]C(z)^(h+2). Including the small widths
gives N_w(z)=P_w(z)+Q_w(z)C(z), with integer polynomials of degree
at most k. Construction is exponential in k, not in queried width.

Prepending silent four-cell cycles embeds any smaller-width history
into this cone domain. Every valid suffix has completions at every
larger width, so the k-bit language is identical for all n>=k+1 and
already contains all possible finite-width words. This says nothing
about equality of frequencies or infinite histories.

Complete cone certificates exclude section gaps 3,5,7 at every width.
The odd nonunit minimum is 9, attained on a foreign width-five orbit;
the canonical width-five period is 13 and does not contain the witness.
Exact generating functions for all gaps through nine are recorded.
The old trailing-one rule already excluded gap three; the new result
includes five and seven, and counts the complete short-gap families.

Uniform-Catalan limiting k-window probabilities are integer multiples
of 4^(-k), positive precisely on the universal language. A right-to-left
suffix is generated from deficit h by occupancy a with probability
(h+3-a)/((h+2)2^(a+1)), 0<=a<=h+1. This is the explicit Doob transform
H(h)=h+2 of the killed centered geometric walk h->h+1-a. The inverse
triangle turns it into an exact limiting-window sampler with polynomial
expected work. It is a full-domain law, not a canonical sampler. The
terminal process is neither first- nor second-order Markov; higher
orders and ergodicity remain unclassified.

Seven dedicated tests pass. The audit independently rebuilds 82498
suffixes and compares 22506 formulas against all 82499 nonempty Catalan
states through width eleven. It separately charges 742491 scalar sweeps
and 7122474 gates for those physical controls, as well as cone validation,
formula construction, and exact-sampler work. Finite sample traces do
not prove a statistical approximation claim; correctness of the sampler
comes from exact rational transition products and the telescoping proof.

This bounded detour is complete. The attempted cyclic-bulk connection
was already covered by the earlier cylinder/seam renewal theorem in
the notes and supplies no new temporal acceleration. Retain the new
enumeration and sampler as mathematical tools, rather than expanding
the small-window catalogue or treating its full-domain probabilities
as canonical data. The next counting advance still needs to skip
temporal layers while preserving endpoint, elapsed time, and terminal
parity. The global subexponential objective remains active and unmet.

The cancellation was initially observed through horizon ten and is now
proved above. A closed evolution for Q_w avoiding the explicit suffix
catalogue remains open, as does any transfer to canonical counting.

## Previous construction: output-aware layers with full ordinary readout

The [layer compiler](../../unary-layer-compiler.md) closes the emitted-word
interface for repeated binary inputs. At each temporal layer it feeds
the previous prefix and loop as shared binary grammars, discovers a
cycle on at most four local states, and constructs the next prefix and
loop. Its aligned preperiod may be conservative; its period is primitive.
No full input-copy configuration orbit is enumerated. Every grammar
node, cached response, layer, and query is charged and capped.

For a Catalan block D, neutral layers, and arbitrary binary-supplied
copy count q, it computes G^t(D^q) and A^t(D^q) as compressed endpoints.
Finite-word flushing also gives the exact terminal count: count R
among adjusted layer states after earlier terminal outputs have arrived.
Counting raw R states is wrong, already for one cell and two sweeps.
The ordinary endpoint, elapsed time, and parity therefore all survive.
D=(1) gives actual canonical O_n intervals and, using the known
n-1-step expansion, corresponding root intervals at every width.

Cold construction at time 9907 on the 24-cell block uses 61416 nodes
and 371463 selected operations, compared with 29721 dispatches plus
1424520 binary transitions for the old compiler. On all ones at the
same time it uses 245154 nodes and 1293784 operations, versus 4755360
dispatches and 8998736 transitions. These are heterogeneous counts,
not a runtime or memory theorem. The enormous-width ordinary queries
are charged too; the all-one time-9907 query adds almost 100000 nodes.

All 24 related tests and 9408 independent physical interval comparisons
pass. Charged scalar periods through width 24 serve as supplied-period
controls, not a claimed period-discovery algorithm. Given the width-50
time 439822, a 50000-node uniform compiler stops after 4027 completed
layers. It returns no power at the requested time. The method still
constructs every temporal layer and has no polynomial grammar bound.
This uniform failure is not an impossibility theorem for width-specific
algorithms.

The next required advance is a genuine temporal transformation on the
constructed prefix/loop family, including its boundary state and adjusted
flush readout. Larger caches or substituting a supplied full period do
not remove the missing clock construction. A bounded probe found no
repeated (period, loop-state, literal loop-word) key in the first 9907
all-one layers, so an immediate bulk-cycle shortcut is not supported by
that range. Do not keep lengthening that search without a new structural
reason. The global canonical counting goal remains active and unmet.

## Previous structure: dyadic spatial periods and resolved first residuals

The [cascade theorem](../../unary-dyadic-periods.md) proves that every repeated
binary input induces a unary configuration walk with period 2^k,
0<=k<=t, at cascade depth t, from any initial configuration. Its
preperiod is at most (3(t-k)+1)2^k-1; the number of distinct
configurations is at most 5*2^(t-1)-1 for t>=1. The complete 63-map
one-layer monoid has only fixed points and two-cycles. Full closure
verification plus an induction proves the all-word/all-depth result.

This improves the old 4^t unary discovery ceiling and explains the
spatial doubling. It does not bound temporal Snaperz periods or prove
dyadic first-erasure clocks. Nor is the local map a complete compiler
summary: 1120 and 2011 induce the same one-layer map but different
two-layer preperiods. Any further composition must retain emitted-word
information. The useful algorithmic question is whether a richer
summary can determine these repeated-input boundary responses without
expanding the entire spatial loop or replaying every temporal layer.
Do not claim a speedup from the 63 labels alone.

The [residual continuation](../../terminal-three-residual.md) computes
H(X)=237197, H(Y)=2555, and first terminal time 227259 for X. X is
noncanonical at width 36, whose canonical period is only 37586. Its
32-cell balanced prefix has a foreign period-409369 cycle and first
terminal time 227250; the four-cell suffix is a silent three-cycle.
No entrance from a larger canonical computation has been established.

One Y erases before X can interact with it, proving H(XY)=H(X).
Thus H(x_n)=n+247185 for 95<=n<=190. Y^2 and Y^3 coalesce after 6324
steps to a 36-cell Z. The corresponding full witnesses at widths
191--286 reach the same 72-cell W after n+16312 steps. H(W) is unknown.
Z has no terminal event in a million further sweeps, which does not
prove a silent cycle or establish its erodibility. W is erodible by
its certified entrance. Preserve this boundary distinction; simply
extending the scalar cap is not a new algorithmic direction.

All 42 related tests, 13,571 unary traces, 1509 independent physical
deletion-period checks, and both charged audits pass. The first residual
clocks were obtained by literal simulation, not accelerated. This
closes their identification while leaving the global counting goal
active and unmet.

## Previous transformation: half-width erasure and a boundary prefix

The [witness erasure theorem](../../terminal-three-erasure.md) proves
A_n^n(x_n)=(120)^floor(n/3)||1^(n mod 3) and an explicit half-width
periodic endpoint for G^n(x_n). A finite payload projection triangle
reduces the first n erasure steps to a two-coordinate walk. This is a
symbolic identity at every width, not a fitted clock recurrence. It
also supplies the ordinary terminal visit count on that first interval.

Three certified pairing rules, taking 6,16,59 steps, give
G^(n+81)(x_n)=D^floor((n+1)/48), where |D|=24. This proves all-width
affine clock plateaus of length 48. The next doubled block emits at
9803 before the single block erases at 9907, and the corresponding
pair/triple erasure endpoints actually differ. Do not infer an indefinitely
iterable doubling rule from the first three successes.

A broader transformation does survive: G^9907(D^q)=X||Y^(q-2) for q>=2,
where |X|=36 and |Y|=24. It is certified by equality of full cascade
configurations after copies two and three, with construction charged.
Thus G^(n+9988)(x_n) has a compressed prefix/tail formula at every width.
X remained at width 36 at the initial 200,000-step cap; its clock is
computed by the subsequent continuation above. All 33 then-current tests,
both diagonal endpoints through width 200, and the charged audit pass.

The next useful question is whether the prefix/tail family admits a
further transformation with controlled cost, or whether this specific
36-cell residual connects to already studied canonical jobs. Preserve
boundary information when composing blocks. Do not substitute a larger
fixed-time cascade catalogue for a complexity argument. The erasure
macro does not automatically preserve the original ordinary endpoint
or skipped terminal parity after its first n-step interval. The global
canonical counting goal remains active and unmet.

## Previous theorem: sharp finite terminal barrier and two compatible erodible lifts

The [terminal-three theorem](../../terminal-three-barrier.md) is uniform over
all widths and periods. A width-n trajectory cannot match a nonconstant
three-periodic terminal pattern for n+2 observations. The forced contact
derivative propagates a rotating nonconstant triple to the left boundary,
contradicting its constant contact. An explicit erodible construction
using one inverse sweep and one appended unit per width attains n+1
observations for every n, in O(n^2) local gates.

Consequently no Catalan cycle has primitive terminal-bit period three,
regardless of its full state period. Constant-zero, constant-one and
alternating entire terminal histories determine erasure core widths
n, n-1 and n-2 respectively. The ordinary compatible-extension theorem
then gives a sharp limit of two successive one-particle lifts from any
erodible cycle. The only persistent maximum word would be terminal 110,
which is impossible. Every infinite compatible chain is therefore silent.

The torsion-transport probe checks all 42 append-one children of the two
width-17 examples; each has a full integer contact basis after at most
27 sweeps. This does not generalize to arbitrary append operations.
The stronger theorem rules out unbounded erodible growth preserving
each old ordinary history; it does not prohibit interior insertion or
changed-arrow transformations. The period-21 spatial pumps remain valid.

Twenty-five tests and all 23,713 states through width ten pass, including
all 117 erodible cycles. The extremal transient constructor is checked
through width 200. Its first fifty full erasure clocks are saved; they
include H(x_46)=127 and H(x_47)=10035. The subsequent transformation above
explains these jumps and reduces the clock to a repeated-block problem.
It does not compute all remaining clocks. Do not expand the
literal compatibility catalogue as a proposed canonical algorithm.
The active exact counting goal remains unmet.

## Previous detour: genuine modular contact relations on erodible cycles

The [contact-torsion classification](../../period21-contact-torsion.md) supplies
new modular relations, not only rational rank deficiency. At width 17,
an erodible 21-cycle has integer contact index two and satisfies
C_2+C_6+C_9+C_16=1 modulo two at every phase. Across all widths, exactly
ten erodible period-21 cycles have contact torsion: eight Z/2, one Z/8,
one Z/20. All have width at most 29. A common determinant-one minor in
the first 23 particle profiles proves that every repeated family with
k>=1 has rank 21 and no torsion; together with the finite remainder this
gives quotient Z^(n-21) for every member at every width n>=30.

Fresh complete graphs and exact integer certificates at every smaller
temporal period show that 21 is minimal for erodible contact torsion.
The width-17 minimum is only inside this period, not among all larger
periods. Full-rank canonical contact lattices retain the earlier unit
minor theorem. The displayed modular statistics are constant on their
specified foreign cycles, not globally conserved on Catalan states, and
do not automatically yield a canonical filter.

The phase-reset continuation was checked against prior work before
expanding it: canonical completion maps often have several image phases,
and both head-only and terminal-only observability already fail on
erodible inputs. Do not re-propose those shortcuts without a new domain
or extra information. The new constructive question is to explain and
transport modular contact relations through local particle compatibility
without needing an entire temporal history. The original exact counting
goal remains active and unmet.

## Previous detour: complete period-21 normal form and synchronizing prefixes

The [all-width classification](../../period21-normal-form.md) closes the existing
period-21 branch. Its complete 48,560-frontier graph has only 156 successful
vertices, with a single unit 21-edge loop. Every nontrivial erodible state
fixed by A^21 lies on one of 66 bounded exceptional cycles or has a unique
particle description B W^k C_j and phase, where |B|=10, |W|=21 and there
are 92 endings C_j. Counts repeat every 21 widths for n>=35, sharply,
and at most 252 states occur at any width. Exact path decomposition,
not extrapolation, proves the statement at all widths.

All endings reset to phase eight; each repeated block then costs 63
sweeps, and the head costs 26. Thus H_j,k(t)=d_j(t)+63k+26, with ordinary
completion endpoint phase thirteen. Terminal visits increase by 3v_j
per repetition. All exceptional cycles have constant completion phase
too. Three synchronizing left prefixes, of lengths seven, nine and nine,
give smaller certificates for this image collapse. This is a concrete
connection to weighted reset maps in synchronizing automata.

Twenty-five related tests, 7,184 independent completion queries, and
11,531 distinct decoded states through width 140 pass. Counts and all
42 compressed completions at width 14+21*10^100 work without expansion.
The full graph and certificate construction are paid separately.

Retain this as a completed mathematical detour rather than extending
the period catalogue. A useful structural question is how to construct
short synchronizing contact descriptions without first computing the
full temporal history, while retaining the weights needed for clocks.
The principal canonical question still requires a transformation that
changes profile shape or temporal clock. Literal canonical particle
pumping remains excluded; the original goal remains active and unmet.

## Previous construction: full completion queries on supplied particle pumps

The [particle-pump compiler](../../particle-pump-completion.md) closes the full
completion interface on any certified word B W^k C, including a fixed
right context. It computes the ordinary
endpoint A^H(x)x, elapsed erasure clock H(x), and post-sweep terminal visits
and parity. Compilation pays O(p(|B|+|W|+|C|)) table work. A query follows at
most 2p edges of the loop's weighted phase function, then skips its cycle
arithmetically. The endpoint is an exact compressed particle description,
with at most 1+floor(p/2) lookups per occupancy and linear-width decoding.
Certificate discovery remains separate paid work.

For the period-21 family every completion ends at phase sixteen. Its
fixed-point clock is 21(3k+2), so completion winding is unbounded despite
a one-state image and one positive marginal. The balanced-prefix bound is
nearly tight: b_*=3k+3 for k>=1. A separate width-nine pair has identical
complete 35-phase erasure-clock profiles on disjoint ordinary cycles, but
terminal counts 25 and 17. Thus the entire clock function still cannot
replace the particle boundary for exact endpoints and integer observations;
the pair does not refute a parity-only readout.

The direct canonical applicability question has a negative answer. On a
canonical full cycle, particle i reaches height i at the root and one at
the all-one state. Distinct amplitudes exclude any repeated particle
frontier, even after cyclic phase shifts and vertical translations. This
does not exclude parameterized transformations, short intervals, or use
inside foreign recursive queries. It prevents treating the fixed-period
pump as a canonical compression rule without a new ingredient.

Twenty-four related tests and 105 independently replayed completion queries
pass, including a compressed k=10^100 control and reparameterized loop
lengths. Bounded broader probes finish periods 22 and 25 with finite width
support; period 27 reaches 500,000 frontiers and remains inconclusive.
No general recurrent-component theorem was obtained. Do not enlarge that
catalogue as the main continuation. The next substantive construction must
change profile shape or temporal clock while retaining an efficiently
verified boundary description. The original goal remains active and unmet.

## Previous result: ordinary erodible cycles can have unbounded width at period 21

The [particle transfer](../../particle-contact-transfer.md) completes the previously
capped period-21 problem. An explicit [family U V^k](../../period21-erodible-family.md)
is erodible at width 14+21k and has ordinary primitive period exactly 21.
Its finite certificate closes a 21-particle boundary loop with zero temporal
phase shift. Thus both the general integer-contact conjecture and the weaker
period-at-least-width conjecture are false. The smallest width of a violating
erodible state is 22, certified by complete graphs at every smaller possible
period and a literal width-22 witness. The proved prime-cycle and cap-four
results survive; these wide cycles reach occupancy eight.

The new representation encodes each contact-normalized temporal particle
profile by up, down, and two kinds of horizontal step. At most binom(2p,p)
frontiers occur, with a poly(p)*8^p construction bound. Exact rotation weights
preserve state counts. Fresh independent graphs agree through period twenty;
all counts through width ten agree with scalar enumeration of 23,713 states.
At period 21 the quotient has 48,560 frontiers and infinite accepted support.
This is an exp(O(p)) fixed-period compiler, not a canonical-period constructor.

There is also an actual endpoint-and-clock reduction. Removing the final
repeated block by erasure from phase t costs 54-t+21[t>=8] sweeps and ends
at phase twelve of the smaller family. Subsequent blocks cost exactly 63.
Consequently H(U V^k)=37+63k, computed directly from the compressed parameter.
Independent tests check the reduction endpoint at every phase. This is a
concrete repeatable transformation, although confined to a fixed-period family.

The next constructive question is how to recognize and compose reusable
particle boundaries without first constructing an entire canonical temporal
history. Use the new family as an exact control for that question. Do not
continue trying to prove the now-false general contact statement or expand
the short-period catalogue as an end in itself. The family alone does not
satisfy canonical feature or sixteen-zero suspension promises, and it does
not turn earlier promised-domain filter obstructions into complete theorems.
The original subexponential counting objective remains active and unachieved.

Earlier sections below record the research status at their respective stages;
their formerly open contact conjecture is superseded by this result.

## Previous detour: erodible snapshots can hide a silent projected cycle

The [contact-lift result](../../contact-lift-obstruction.md) tests the proposed
induction on the full/stopped mass projection. It fails even with strong
snapshot promises. The five-step A,P,A,A,A loop on six cells consists
entirely of ordinary erodible states, visits every prefix contact, and
has exact integer row lattice

    {v in Z^6 : v_3+v_4-v_5-v_6=0},

of rank five and quotient Z. All its states occur on one ordinary
sixteen-cycle; its P edge bypasses eleven intermediate phases. One omitted
contact row completes a unit six-by-six minor. Thus the ordinary lattice
conjecture is not refuted, and arbitrary A/P induction cannot prove it.

There is a new uniform compatibility certificate. For a supplied cyclic
word of p width-m projected states, construct every one-particle fibre
(t,r) and its exact A/P successors. There are at most p(m+1) vertices and
two outgoing labelled edges per vertex. A higher ordinary realization
must follow a closed walk in this graph, including when its period is a
multiple of p. If no cyclic vertex has r=0, cut m can never contact zero
in any periodic ordinary completion, excluding every erodible completion
at every larger width. Positive graph outcomes remain necessary rather
than sufficient for a larger ordinary realization. Construction is O(pm)
selected arithmetic/coordinate work on the supplied word, not a fast
constructor for that word.

For the six-cell loop, the sixteen-vertex, twenty-two-edge graph has just
five cyclic vertices, all with positive fibre. Its unique cyclic component
also requires an upper P, excluding an ordinary width-seven lift. An
explicit silent ordinary width-eight five-cycle does realize the history.
Appending any Catalan suffix preserves it, giving C_(N-8) sources with
the same entire six-mass history. Root-composition tails give 2^(N-9)
distinct width-N sources with core exactly eight for every N>=9. All
projected snapshots still satisfy ordinary erodibility. These are fixed-
retained-mass false positives, not a general algorithmic lower bound.

The audit checks 6,873 actual projected cycles from all 23,712 states
through physical width ten, including 901 projections of erodible parents
and 1,787 strictly shorter projected periods. None is falsely excluded.
All 26 related tests pass. Nineteen current source and two fixture hashes
match; one amended historical proof-note hash is recorded separately,
with no historical numerical result substituted for fresh verification.
A separate period-fourteen erodible example also refutes elimination
using only raw row pairs modulo previously certified coordinate units.

Do not enlarge the catalogue as the main continuation. The substantive
question is now whether a nontrivial contact relation generally forces
a missing contact through particle feedback under the ordinary boundary
rule. The example supplies one complete instance of that mechanism;
it does not prove the ordinary erodible lattice conjecture or the counting
goal. The original subexponential objective remains active and unachieved.

## Previous construction: coupled observers close; pause guard-policy tuning

The [coupled reach construction](../../coupled-reach-profiles.md) carries the
first-reaching observation through the existing floor, periodic-prefix
and deferred-reset shortcuts. Unlike additive terminal counts, this
existential observation needs no unique rightmost-tree owner. Collect
position/time witnesses from all materialized trees and take suffix
minima. Deferred intervals can overlap and arrive out of temporal order.
Tree birth supports are inherited from consumed operands, except that
grafting two empty trees creates a singleton at the following actual
sweep. The proof treats that event explicitly. Only the first prefix
kernel interval needs inspection; a first emission or pull reaches its
last coordinate and makes later prefix observations redundant.

This observer preserves the coupled construction schedule before caps,
adding metadata but no sweeps or child queries. Native whole-floor powers
also have an optional finite-guard entry point, with at most one guard
before their coupled remainder. All work and live ledger storage share
the existing caps, including failed probes and cleanup.

The fair three-way comparison rejects this guard policy as a performance
replacement. Nineteen cold powers cost 723,072 / 769,131 / 907,320 selected
operations for the existing coupled engine, observer, and guarded variant;
gates are 104,864 / 104,864 / 128,325. No individual guarded power improves
either measure over the existing coupled engine. At width 50, selected
operations are 37,676,346 / 41,444,823 / 66,610,116 under the largest cut,
and 34,366,371 / 37,664,213 / 58,687,133 under balanced cuts. The three hard
codes total 39,850,902 / 43,708,355 / 71,614,762 operations. The observer
preserves every completed counter's and code's gate/sweep totals.

Both variants reproduce all 33 complete canonical controls and all three
hard codes. All four width-69 attempts remain capped at completed outer
clocks 68 or 439,841, with no new period. The audit checks 8,220 full small
profiles per cut policy, 18,459 direct reset queries, huge supplied powers,
and the saved stopping controls. Twenty-nine related tests pass; all 27
source and three fixture hashes match. Reference work is separately paid.

Whole-power first-contact probing also loses on both saved completions:
49,506 versus 20,708 operations at first contact 174, and 51,397 versus
18,449 at contact 155. Retain direct stopping and the original coupled
performance baseline. The implementation gap from the preceding turn is
closed; do not continue with guard threshold or cut-search tuning. A
counting advance needs a structural identity for the smaller stopping
clocks with a bounded construction, rather than more observer plumbing.

The reusable theorem is that first-occurrence observations can tolerate
overlapping component histories when edit births inherit their witnesses
or explicitly report new ones. It is a valid research result without a
counter speedup. The next mathematical detour can return to the exact
residual integer quotient for nonprime erodible contact lattices: seek a
dynamical explanation under interacting prefixes, rather than a larger
census or more nonerodible torsion examples. The original counting goal
remains active and unachieved.

## Preceding construction: exact first-contact guards, but no counter speedup

The [reach-profile construction](../../reach-guard-profiles.md) supplies the
previously missing finite zero-buffer guard. For a width-n ordinary
power, store the first time its rightmost occupied cell reaches each
position. A compact envelope keeps the starting reach and only newly
reached levels. Composition appends new records; loop repetition reuses
the first lap. During a proper-prefix completion, the nonempty growing
suffix always contains the rightmost occupied cell, so its smaller
profiles supply these times with known spatial and temporal shifts.
Independent shield splits work similarly. All original marker histories
and terminal counts remain exact.

A zero cut c with prefix mass c<m<n gives the smaller completion
v=x[:c]||0^(m-c), of width m. A stopping query constructs the first time
v reaches position c. Before that time the boundary gate must have zero
left input, proving exact independent evolution of the real prefix and
deficient suffix. Factor the suffix into ordinary Catalan forest powers.
The completed prefix supplies initial markers at or before c; beyond c
all markers lie in the last forest component. The last nonempty component
supplies rightmost reach. Thus the guarded transformation itself returns
a full reach profile and closes recursively on smaller widths. A guard
cannot skip the canonical root because its right suffix retains positive
mass. No future contact clock or boundary word is supplied for free.

The stopping evaluator consumes safe macros and truncates the first
contacting macro by a paid ordinary power query if needed. Such a macro
can still extend well beyond contact; its construction cost is included.
The output bound is polynomial in width and logarithmic in time, not a
bound on recursive construction. All caches, stopping tables and live
guard/forest references share the same execution caps.

At clock 53 of the designated width-34 source A, cut 19 has completed
width 22 and first contact 174. The exact safe block spans 173 sweeps,
32 pulls (18 positive) and 19 unit emissions across the earlier cut 17.
Constructing its guard and suffix powers costs 22,535 selected operations,
209 smaller sweeps and 3,799 gates versus 5,709 literal full-width gates.
The guard still makes 174 stopping macros. This is a paid smaller-state
reduction, not logarithmic construction of the clock.

The full comparison rejects this policy as a replacement counter. Across
nineteen cold powers, it uses 1,213,165 selected operations / 192,294 gates,
versus 723,072 / 104,864 for the coupled engine; every individual control
is worse on both measures. The ordinary reach-profile baseline costs
1,249,205 / 237,840. Width 50 completes correctly but uses 79,886,561 and
72,232,382 selected operations under the two cut policies, roughly twice
the coupled totals. The three hard codes cost 86,777,112 operations versus
39,850,902. Both width-69 attempts remain capped at outer clocks 68 and
439,841. Retain the coupled engine as the performance baseline.

Twenty-eight related tests pass. The audit checks 8,220 full profiles
per small cut policy, all 2,806 initially unoccupied stopping thresholds,
all 2,550 eligible small zero cuts (940 accepted), the nineteen cold
powers, the long block's actual flux, 33 completed canonical counts,
three full hard codes, huge stopping horizons and cleanup on caps.
All 24 source and three fixture hashes match. Nested guard probing is
valid but more expensive on the designated sources, so the default
disables it during a guard construction; ordinary smaller recursion
continues. Finite threshold/cut policies are explicit in the artifact.

The guard is now constructed, but this implementation is not cheap
enough. It extends the original completion/split engine and does not yet
carry reach envelopes through the later floor, periodic-prefix and
coupled-reset shortcuts. Thus the complete comparison does not isolate
guard overhead from the loss of those accelerations. The subsequent
[coupled observation](../../coupled-reach-profiles.md) above now closes that gap,
including intervals when the entire right forest is empty. Its minimum
ledger avoids tracking a unique rightmost tree, and the complete fair
comparison still rejects the tested guard policy as a counter speedup.

The larger target remains a structural clock or compressed identity for
these smaller stopping computations, with a controlled construction cost.
Do not describe observer closure as a subexponential algorithm or spend
another cycle only tuning guard thresholds and search breadth. The
original counting goal remains active and unachieved.

## Current performance baseline: full forest profiles under shared budgets

The [complete-counter integration](../../coupled-profile-counter.md) closes the
endpoint-only gap on whole native positive-color shields. When the joint
floor leaves a full-width leading factor, the whole word is terminal-zero
and its only proper initial balanced prefixes have width one or two.
Their known deletion codes supply all marker histories independently of
the endpoint constructor. The deferred forest therefore gives a full
profile on this class. Smaller floor factors and accepted short-period
prefixes keep their earlier reductions. All coupled ordinary child
queries have smaller width and return to the same outer profile engine.

One ledger now includes all ordinary and kernel sweeps, selected work,
retained caches and live forest/compiler records. The default kernel
cache lasts for a top-level reset-power call and its recursive children;
ordinary child-profile caches persist. A persistent-kernel control reaches
the record cap at width 50, outer clock 170,631. Query-local release avoids
that failure, but permits recompilation in later queries. Do not carry
the once-per-state compiler claim across separate released tables.
Ordinary exact full-word loop detection is retained in 1,024-sweep blocks
so huge supplied horizons on short silent cycles still complete. This
is not a new compressed controller identity.

Under the same 2-million-sweep, 300-million-operation, 200,000-reference
caps, width 50 completes with 37,676,346 selected operations for largest
cut and 34,366,371 for balanced cut, reductions of 19.97% and 21.49% from
the periodic-prefix baseline. Gates fall 25.63% and 27.43%. The three hard
deletion codes use 39,850,902 selected operations versus 50,315,503. Width
35 makes no coupled query and has 0.0892% guard overhead. Both width-69
runs remain capped at the same completed outer clocks, 68 and 439,841.
Their smaller partial work counts do not establish completed-run savings.
Wall times are mixed; report the explicit work improvements precisely.

All 33 completed canonical controls and three full hard codes match
independent references. Twenty-eight related tests pass. The audit checks
8,220 small full profiles per cut policy, nineteen fresh paired residual
powers, two horizon-10^50+13 controls, cleanup and common-budget ledgers.
All 21 source and two fixture hashes match. Full records and the proof
of marker substitution are retained in the linked note.

This is the current full-counter implementation for evaluating new
coupled identities. The next substantive target remains a transformation
that skips several actual controller returns, retaining feedback,
endpoint, clock and terminal parity with all construction charged. Do
not replace that target with cache-size tuning or more literal-chain
catalogues. The H<=K R barrier for literal kernels and explicit return
iteration remains; no subexponential counter or new canonical period is
proved. Mathematical detours remain welcome when this search stalls.

## Completed detour: odd-cycle selections have unbounded contact torsion

The [odd-cycle wave theorem](../../odd-cycle-wave-contacts.md) gives occupancy-
four silent products with contact torsion exactly (Z/2)^k for any k.
Attach pairwise coprime axes a_i=2 modulo 3 to each odd graph cycle.
For each edge use waves of period a_i a_j, retaining the phase for every
residue pair that is either both zero or both positive. Its phase is
p-1-r, where r solves the two residue congruences. Distinct graph cycles
use globally coprime axes. No native even-sector promise is made.

At any residue assignment, an odd cycle has an odd number of equal-color
edges. The wave identity h(t)+h(t+1)+h(t+2)=1-delta(t) transfers this to
an even sum of the selected head contacts. Conversely, every selected
residue cell occurs alone by alternating colors on the remaining path.
Singleton differences and a three-equal-edge assignment generate the
entire even-sum lattice. The same three-time identity transfers these
integer combinations to physical rows. Thus, with M_g heads in group g,

    Z^N/L = Z^(N-1-sum M_g) (+) (Z/2)^k.

Membership requires zero interior columns, equal endpoint coordinates
and an even head sum in each group. Every head has exact order two in
the quotient. At most fifteen physical rows, at directly constructed CRT
times, witness twice that head; no product-period table or inverse-filter
traversal is used. Metadata and sparse witnesses have polynomial bit
complexity in the binary axis inputs. The sequence a_0=2,
a_(j+1)=3 product_(i<=j) a_i-1 provides arbitrarily many admissible axes,
so torsion order and rank are unbounded. The exponent stays two.

The smallest audited triangle (2,5,11) has width 1,001, period 110, 57
heads and contact rank 58. Thirty related tests pass. The audit checks
two complete physical cycles, independent integer indices, 400 signed
membership cases, 144 full small-head witnesses, every singleton cell
of a five-cycle and a two-triangle product, and independent component
cycles. All ten source hashes match. Four triangles give width 29,707,040,
known period 44,290,795,173,348,130 and torsion (Z/2)^4. Metadata and four
full reduced-coordinate witnesses cost 2,682,354 selected operations,
including sixty formula contact rows; no physical state or product orbit
is expanded. A binary huge-axis control constructs only metadata, a
sparse certificate and coordinate queries.

This settles the possibility left open by the complete-phase wave result:
multiple partial phase groups can fail saturation already at cap four.
The complete-phase theorem remains valid; projecting a saturated integer
lattice need not preserve saturation. Every individual component still
has a saturated rank-two lattice. These products are all nonerodible,
so the general erodible conjecture and the canonical counting goal remain
unachieved. Retain this as a completed structural detour. On the counting
side, that checkpoint had no constructed first-contact guard for a zero
buffer. The subsequent reach-profile result above supplies an exact
constructor, but its whole-counter policy loses to the coupled engine.
Its internal stopping cost is now the explicit unresolved part.

## Previous detour: wave contacts are consistent signed marginals

The [wave-contact theorem](../../wave-contact-marginals.md) proves an all-width
positive closure result beyond coprime synchronization. For every chosen
wave width w>=5, concatenate one copy at each of its p=3w-8 phases. Any
collection of these complete groups has a saturated integer contact
lattice, even with arbitrary gcd overlaps. All interior contacts other
than block heads vanish, and all endpoints share one coordinate a.
For group head arrays z_i, exact membership is:

    sum z_i = ((p_i-1)/3) a;
    residue sum(z_i,c mod g) - residue sum(z_j,c mod g)
       = ((p_i-p_j)/(3g)) a,  g=gcd(p_i,p_j), every c.

The proof uses h_p(t)+h_p(t+1)+h_p(t+2)=1-[t=p-1 mod p]. The temporal
filter I+S+S^2 is unimodular on zero-sum integer coefficient words whenever
the full period is coprime to three. Contact differences therefore equal
residue-incidence differences. CRT digit coordinates give an integer
extension of every compatible signed marginal family, even with cyclic
overlaps. This is a signed lattice statement, not nonnegative marginal
realizability. The rank is sum phi(d) over divisors d of at least one p_i,
computed by merging inclusion-exclusion coefficients at equal gcds.
The entire quotient is free abelian. Arbitrary phase selections at just
one wave width also have saturated lattice of rank min(s+1,p), where s
counts distinct selected phases. That theorem does not cover multiple
partial groups; the subsequent odd-cycle construction above proves
explicit nonsaturated families of that type.

The constructor uses no ordinary sweep or product-period table. Membership
costs O(b sum p_i) integer operations on b explicit head arrays, plus gcds;
rank construction costs O(bD) gcd/dictionary steps for D retained gcds.
The explicit O(P) inverse filter is a verification helper and is never
used by the symbolic constructor. Twenty-five related tests pass. The
audit checks complete scalar cycles for 71 components and ten products,
1,600 signed membership cases against integer bases, ranks modulo five
primes, and 1,080 integer inverse-filter words. All ten source hashes match.

The large overlapping control uses every pair product of prime axes
2,5,11,17,23,29,41,47 as a wave period. Its 28 complete groups have width
3,981,107, period 2,403,527,830 and rank 11,434. Metadata, four formula
contact rows, a signed membership query and 112 coordinate queries cost
406,430 selected operations on 12,463 head coordinates, with no literal
orbit traversal. The huge period was already known from the wave theorem;
this is a new lattice calculation, not a new period-discovery algorithm.

This completes a useful mathematical detour and explains one family where
noncoprime synchronization preserves saturation. The earlier native
torsion examples have different head words and remain valid. All wave
products here are silent and nonerodible, so the general erodible integer
contact conjecture remains open. Do not infer a canonical contact formula
from this family or enlarge its catalogue as a counting substitute.
The main unresolved target remains a constructor that skips multiple
actual controller returns with feedback, endpoint, clock and terminal
parity retained. The original counting goal is active and unachieved.

## Previous counting result: defer forest powers until their next contact

The [deferred forest construction](../../deferred-reset-coupling.md) batches
child computations across successive coupled returns. At global time t,
each component stores (y,s), representing A^(t-s)y. A graft materializes
only the first two trees; a pull materializes only the first. Other trees
retain their timestamps. When an edit consumes the last tree, flush its
terminal observations through t and date its replacement at t. The
successive last-tree intervals partition post-sweep times 1,...,H exactly.
The prefix controller and every demanded payload remain constructed.

If the suffix initially has mass M and N nonempty trees, with U unit
arrivals and total pulled payload C, the number Q of positive-duration
nonempty child queries obeys Q<=min(3U+M,N+U+C)<=2U+M+N. Each nonempty
component instance is queried at most once before consumption or final
output; zero pulls only inspect empty trees. There are still exactly
2U+P+F materialization checks for P pulls and F final components. The
live forest uses at most m+1 records and m coordinates at suffix width m.
All child construction, surgery, clocks and empty checks remain paid.
This bounds query count, not answer cost or the number of controller
returns. The old H<=K R barrier is unchanged.

On nineteen cold residual powers, selected operations fall from 802,724
to 658,271 (18.00%) relative to eager reset coupling; gates fall from
101,194 to 97,746 (3.41%). The two designated width-34 powers now cost
29,130 and 34,565 selected operations, with longest deferred child powers
413 and 393. Their exact controller ledgers agree with eager evaluation.
Three quiet controls have 13--15 more selected operations, and six other
controls have more gates. Fewer child queries do not guarantee less
recursive gate work on each input. Four longer cold controls also agree.
Twenty-three related tests pass, and the audit checks 8,220 small queries,
mass/query/record bounds, terminal clocks, caps and independent references.
That standalone audit preceded the complete-counter integration above;
it did not run a complete canonical counter or a new width-69 attempt.

The attempted repeated controller segment has a precise failure. At
clock 53 of source A, its seventeen-cell prefix q with 00||3110||0 on
the right returns after 208 sweeps as q||00||1300||0, silent at that
outgoing boundary. But the second proposed lap from 1300 reaches a
positive terminal at sweep 205. Exhausting all fourteen four-cell Catalan
inputs finds only the first silent return. This specific finite guard
family does not close; the finite table is never used by the new solver.

Retain deferred evaluation as the cheaper forest implementation on these
inputs. The next substantive target remains a rule skipping several
actual controller returns, including feedback and the complete clock.
Do not describe batching child work as removing explicit return iteration,
or pursue the failed 208-loop by merely enlarging its literal catalogue.
If no parameterized return identity emerges, take a mathematical detour
as the user permits. The original counting goal remains unachieved.

## Previous result: coupled reset returns close on a Catalan forest

The [reset-coupling construction](../../reset-coupling.md) provides the next
exact transformation for actual hard powers. At a chosen cut, internally
sweep the prefix. Terminal zero emits nothing, terminal at least two
emits one unit, and terminal one requests the actual suffix head. Before
that pull the prefix determines its own schedule and emits at most its
initial surplus many units. The next payload is read from the computed
suffix; the construction does not take a boundary word as an oracle.

Every deficient suffix factors uniquely into Catalan words separated by
fixed zeros at its descending record heights. Ordinary powers act on
those components independently. Appending a final zero identifies them
with an ordered plane forest. A unit arrival attaches the second tree
as the first root's last child; clearing a head of degree c detaches its
c children, preceded by the now-isolated root. This is an exact closed
graft/detach/power family. All ordinary child queries have width at most
the right block's width, strictly below the full source width.

The open prefix map is injective across masses: its output terminal tells
whether to add back a unit before applying A^-1. Its bounded graph has
pull-ending chains and silent cycles, with no transient entering a cycle.
Store chains backwards and extend them at their outer end; every prefix
state is swept and stored once. For mass at most N and maximum prefix
width B, K<=binom(N+B+1,B)-1, with O(B K) coordinate construction/storage
apart from integer/dictionary costs. This bounds the kernel compiler,
not subsequent return iteration or child queries. The balanced split
used in the finite audit is not the B=o(N) asymptotic regime.

The two designated width-34, horizon-435 powers fall from 66,393 selected
operations each to 46,332 and 49,465, including all construction and
suffix work. Gates fall from 14,959 each to 5,812 and 6,359. They process
81 and 82 actual pulls, including zero-payload demands; their largest
Catalan child width is fifteen. Across all nineteen cold residual powers,
selected work falls from 1,120,158 to 802,724 (28.34%) and gates from
244,864 to 101,194 (58.67%). Two controls are worse in selected work.
These are selected powers, not full deletion-code or canonical counters.

Eighteen related tests pass. The audit also checks 8,220 power queries on
all Catalan states through eight, 4,110 independent forest factorizations,
four longer cold controls, exact observations and compiler state counts.
Constructor and tail engine have separate explicit caps, and their costs
are added. The evaluator returns endpoint, clock and terminal count, but
not all initial-prefix marker histories; no full-profile substitution or
new width-69 count is claimed.

There is a proved iteration barrier: without a quiet-cycle shortcut,
H<=K R for H traversed sweeps, K explicitly compiled prefix states and
R processed reset blocks. Thus this literal-kernel, explicit-return class
costs Omega(sqrt(H)). No canonical phase has a permanently quiet proper
prefix, since every proper cut is active during root expansion. A full
canonical traversal therefore obeys the bound with H=p_n. This is a bound
in the period, not an exponential lower bound in n; growth of p_n remains
unproved. Variable cuts and free reuse of paid kernels do not remove it.

Keep the forest reduction as an exact building block. Next seek a
composable identity spanning several successive grafts, root detachments
and child powers with the actual prefix controller included. Require an
exact saving across multiple nonzero exchanges on a saved hard input,
with guards and all child construction charged. Merely increasing the
prefix width, merging zero-payload pulls or caching more literal chains
does not address the proved iteration barrier. Do not present the finite
power savings as a subexponential counter or stop at more barrier
refinements. The original objective remains active and unachieved.

## Previous result: independent cuts leave linear native cores

The [autonomous-cut theorem](../../autonomous-cut-obstruction.md) identifies
the exact limit of persistent contiguous factorization. A cut can be
removed while preserving every intermediate ordinary power exactly when
its signed mass flux is zero on every sweep. The union of active cut
edges therefore gives the finest independent interval partition. Each
witness also forbids a permanent cut at every phase of the full cycle.

For even n>=6, the native source V_n=(2,3,1^(n-5),0,0,0) has chi=1,
eta=0, initial occupancies at most three and height at most three. One
sweep sends a unit across every cut 1,...,n-3. The joint-color floor
fixes its last two zeros, proving that its finest permanent component
widths are exactly (n-2,1,1). It shares a cycle with
F_n=(n-2,0,2,0^(n-3)) by an explicit n-4-step expansion formula.
The maximum occupancy of that cycle is exactly n-2, and its unique head
peak is F_n. No formula for its primitive period P_n is obtained.

The smallest proper permanently terminal-zero prefix has width n-1
and period P_n. Thus even unlimited period search cannot give this
family a short autonomous prefix; explicitly listing the successful
prefix certificate costs at least P_n phases. This excludes a uniform
decomposition into sublinear independent components on the native
domain, not arbitrary coupled or arithmetic transformations. The family
is noncanonical and exponential growth of P_n is unproved, so this is
not an exponential lower bound for canonical counting.

The fresh observer reproduces all three current hard-code work ledgers.
Among nineteen selected costly powers, ten have an interval component
of at least 80% of their width. Two width-34 queries require components
of widths 31 and 32. Their zero-ending prefixes through width twelve
all leak within fourteen sweeps. Another query instead has a twelve-cell
silent prefix of period 152, beyond the compiler's period cap. These
causes must not be conflated. A width-32 prefix that remains quiet through
435 sweeps leaks at 1,026, also showing why finite silence is insufficient.

Twelve tests pass. The audit independently checks all interval fluxes,
bounded prefix probes, 62 family expansion widths and ten complete small
family cycles. Solver work, observer work, diagnostics and references
are separate and retained. There is no new counter implementation or
width-69 run in this follow-up.

Keep the compiler's verified savings, but stop enlarging independent
prefix tables as the main route. Next attempt a coupled return
transformation on the second and third retained width-34 queries from
the width-50 job in results/autonomous-cut-obstruction.json. It must
summarize multiple actual boundary exchanges and preserve endpoint,
clock and terminal parity with construction charged. A supplied boundary
history cannot replace the missing feedback constructor. Do not spend
another cycle merely strengthening this fixed-cut obstruction or
cataloguing the new family's periods. Mathematical detours remain
available if the coupled construction stalls. The original objective
is unachieved and remains active.

## Previous result: compile silent surplus prefixes on actual hard powers

The [paid prefix compiler](../../periodic-prefix-profiles.md) follows the
contact detour with an exact endpoint transformation. A k-cell prefix
q of mass k+s is simulated until it leaks, reaches the explicit period
cap, or returns with terminal zero at every phase. A certified silent
cycle supplies its endpoint at arbitrary time. Its fixed height s
forces permanent first crossings of levels s-1 through zero. Removing
their separator zeros gives ordinary Catalan factors whose widths,
together with q padded by s zeros, sum to the original width. The padded
prefix is answered directly, even if it retains the whole original
width. The implemented native nonzero-color guard also supplies exact
marker histories and terminal parity.

Defaults are prefix width at most twelve, period at most sixty-four,
and power horizon at least 128. Existing joint-floor splits take
priority. Every probe and stored phase is charged, including failed
recognition; a period-capped probe is not a proof of eventual leakage.
Completed runs have exactly one fresh compiler sweep per retained memo
entry. The silent-capacity prefilter bounds the mass at each width, and
all retained states end in zero, giving exp(O(B log(B+1))) possible
entries at maximum width B, independently of the outer length.
This bounds accumulated fresh probe work and storage, while leaving
repeated recognition and unresolved recursive powers uncontrolled.

The actual width-34, horizon-435 query drops from 63,572 to 6,417 selected
operations, including its thirty-phase certificate. Across the three
hard codes, selected work falls from 52,491,743 to 50,315,503 (4.15%),
and gates from 11,858,496 to 11,350,231 (4.29%). Complete width-50 counters
save 4.06% and 4.41% under the two policies. Width 35 is slightly worse.
Twenty-three tests and the matched audit pass: all 33 completed canonical
controls and all three hard codes agree with independent references.
The discovery diagnostic is saved separately and supplies no table to
the cold solver. Both width-69 attempts still cap at the same outer
checkpoints as joint floors; neither returns a period.

Keep this exact transformation and its bounded compiler. The next
question is which remaining costly cores require a longer autonomous
period, and which require an interacting boundary description. Seek an
exact transformation for one of those actual inputs, preserving endpoint,
elapsed time and terminal parity with all construction charged. Merely
raising width/period caps or collecting more isolated silent cycles
does not resolve coverage or bound the recursive computation. A useful
detour remains welcome if this structural question stalls. The complete
subexponential counting objective is still open.

## Completed detour: synchronized native products create integer torsion

The [phase-product theorem](../../phase-contact-torsion.md) gives a structural
limitation on transferring integer contact properties through independent
blocks. A native silent block of period 2q with only the first proper
contact has rows e_w+[head=1]e_1. Concatenating its q even phase shifts
makes odd rows the common endpoint indicator, while even rows are that
indicator plus a cyclic-convolution matrix C of the even head-contact
word. The ambient quotient is exactly

    Z^(wq-q-1) (+) (Z^q / row_Z(C)).

The known period-sixteen and period-eighteen buffers and the new
twenty-cycle give determinants 3, 4 and -8. Exact congruences identify
their finite quotients as Z/3, Z/4 and Z/8, not merely groups of those
orders. Every component lattice is saturated. Products have widths
80,90,120 and ranks 9,10,11 respectively. Appending phase-zero component
copies preserves rank and torsion, giving three all-width arithmetic
families with occupancy at most six and fixed primitive periods.

Fourteen related tests pass. The audit independently checks all component
phases, rational determinants, integer bases, ranks in four characteristics,
and explicit full-coordinate integer combinations witnessing the torsion.
Twelve product controls are replayed completely; symbolic widths above
10^100 use only fixed component construction and coordinate queries.
The result disproves saturation preservation for arbitrary synchronized
products, without affecting the earlier coprime-period theorem.

All these examples are nonerodible. No proof of the general erodible
integer-contact conjecture, or of its residual-row induction, was
obtained. Do not treat the examples as counterexamples to that conjecture
or as a complexity obstruction to general counters. The detour is
complete: more isolated torsion orders are not the next target. A useful
continuation either uses erodibility to control the remaining integer
relations, or returns to exact endpoint/clock transformations on the
costly canonical computations. The subexponential objective stays open.

## Previous result: a new six-cell invariant, with no total-work improvement

The [six-cell theorem](../../six-cell-floor.md) resolves the previous proposed
prefix-reachability test. A fixed graph of 114 normalized prefixes and
171 edges, reconstructed independently with 1,405 scalar boundary
updates, gives a new conserved bit rho in the native even sectors.
Exact values zero through four and two larger parity categories suffice
at arbitrary occupancy. Every positive state has chi=eta=1 and the
all-time bound H_5,H_6>=5. Two width-twelve states with the same earlier
colors have different rho values, proving additional information.

The stronger floor gives permanent first crossings of levels four
through zero. Completing the leading prefix by four zeros and removing
the separator zeros produces independent ordinary Catalan factors, with
exact endpoints, clocks and marker profiles. The previously unsplit
26-cell hard power becomes widths 24 and 2. The construction needs a
constant table and linear recognition/assembly, with all recursive work
charged. The leading factor can nevertheless keep the whole width.

The transition audit checks all 3,544 native states through width twelve;
exactly twenty have rho=1, forming a twenty-cycle. Twenty-one related
tests and the matched counter audit pass. There are 492 level-five
splits across the three hard codes, but their gate work drops only
from 11,858,496 to 11,841,848, while selected work rises from 52,491,743
to 52,515,189. Both complete n=50 policies also use slightly more
selected work. The n=69 caps and outer checkpoints remain unchanged.
This is an all-width invariant and a valid transformation, not a new
counter-performance result or a subexponential bound.

Keep the certificate and experimental variant. Pause expansion into
larger isolated prefix tables: the current experiment has already shown
that more certified cuts need not reduce total construction work. The
next structural target is a parameterized explanation of these stable
height floors, or a different exact return transformation that handles
the remaining core. Any claimed speedup must include construction,
recognition and all child queries. A mathematical detour establishing
other Snaperz structure remains worthwhile under the user's steering;
do not equate it with progress on the canonical complexity bound.

## Previous result: both native colors construct independent endpoint factors

The [joint-color floor](../../color-floor-profiles.md) proves the sharp all-time
bound H_3>=kappa=2 chi+eta in the even sectors. The proof is a direct
parity-and-color case analysis, independently checked by 197 finite
prefix categories. For kappa>0, the first rightward occurrences of
levels kappa-1,...,0 are permanent inactive cuts. Completing the leading
prefix with kappa-1 zeros, removing a separator zero at each subsequent
height drop, and retaining the final suffix gives independent ordinary
Catalan factors whose widths sum to the original width.

This generalizes both the prior surplus-one split and the balanced
silent-prefix split. It supplies exact full profiles: the final suffix
provides terminal visits and outer markers, and the only initial markers
before the certified silent prefix have sizes one or two with explicit
short deletion codes. Native nonzero-color code queries can return a
shield immediately. Consequently every erodible even-sector state has
chi=eta=0. The converse fails at the displayed silent native eight-cycle
starting (1,1,1,3,1,1,0,0); no complete membership test is claimed.

The complete factor-transition audit checks 23713 Catalan states through
width ten, including 384 recognized inputs and 126 nontrivial splits.
Sixteen tests pass with related suites. The matched profile audit retains
the original domains, policies, caps, cold controls and independent
references. All 33 completed canonical controls and all three hard codes
match. Their selected work totals 52491743, versus 53326948 for surplus
splitting and 58906834 originally; gates total 11858496 versus 12259599
and 13957944. There are 2240 level-three splits across those hard jobs.
Their shield-code certificates remain zero: the saving comes from powers.

The complete n=50 counters use 49069893 selected operations with largest
cuts and 45794933 with balanced cuts. The n=69 largest run hits the
record cap at outer clock 68; the balanced run hits the sweep cap at
outer clock 439841. No period is returned for either. Recognition costs
still outweigh the small gate saving on some controls, and the remaining
factor can retain the whole source width. No subexponential recurrence
or uniform speedup follows.

The known colors give a sharp H_3 floor, so the next step had to add
information. Test an exact, capped prefix-reachability graph on the
remaining costly core inputs, extracting a persistent height floor from
the component containing the supplied prefix. Every real cyclic prefix
trajectory must stay in that component. A positive floor can then feed
the proved inactive-cut factorization. Charge graph construction and
every boundary choice; cap exhaustion is inconclusive. Inspect existing
prefix-projection work first, and do not expand window sizes merely to
refine membership filters. The new criterion is an additional exact
endpoint factor on a hard input, with a justified construction cost.
The six-cell result above now supplies that factor and measures its
limited benefit; this paragraph records the earlier test proposal.

## Previous result: a surplus cut reduces actual hard power computations

The [surplus-profile transformation](../../surplus-profiles.md) goes beyond
balanced-prefix recursion. In a whole color-one block inside an even
sector, H_2>=2 throughout the cycle. Height propagation then makes the
first cut m>=2 with H_m=1 permanent, with a zero coordinate at that cut.
It is odd. Writing x=q||y||0 with |q|=m gives the exact all-time identity

    A^t(x) = A^t(q||0)[:-1] || A^t(y) || 0.

Both factors are ordinary Catalan states in the corresponding even
sectors. If m<n-1 their widths are smaller and sum to n. The outer
terminal count is zero and the singleton marker, when present, deletes
at time one. The new ingredient relative to the preceding analytic
prefix kernels is an unbalanced inactive cut; neither factor needs a
supplied period or a recognized waveform.

This transformation has real coverage on the saved hard jobs. Their
gate work falls from 13957944 to 12259599 and selected operations from
58906834 to 53326948. The width-50 code supplies most of that saving;
recognition costs slightly outweigh the gate saving on the other two.
The complete width-50 counters use 49874404 versus 55468332 selected
operations with largest cuts, and 46925010 versus 52564732 with balanced
cuts. All completed outputs agree with independent references.

The matched audit covers the same full small domains, 35 canonical
attempts, hard codes, and huge-power controls as the baseline. Twenty-one
tests pass with related suites. Both width-69 attempts remain capped:
largest cuts hit 200000 records at outer clock 68; balanced cuts hit
300 million selected operations at outer clock 73359. The latter's
baseline reached 439841 before its record cap. The split does not give
a uniform speedup and its extra recursive construction can be harmful.

The no-split case m=n-1 remains substantial. Two explicit surplus-two
silent buffers of width eight and primitive periods 16 and 18 embed
every native ordinary trajectory as Q||x||00, at width n+10, in a whole
color-one block with no proper surplus-one cut. For native even period p,
gcd(lcm(16,p),lcm(18,p))=p; the 18-buffer's specified inner terminal parity
also preserves epsilon. This is a reduction, not a lower bound, and
endpoint powering is not silently identified with period finding.

Next concrete test: determine whether the existing four-cell invariant
can certify higher permanent height floors on the remaining costly
cores, hence inactive cuts with greater surplus. A valid extension must
derive its floor at every phase and reconstruct exact ordinary factors;
finite observed zero columns do not suffice. Keep the current split as
a verified transformation. Do not assume the remaining no-split class
is easy, increase census/cap budgets without a new mechanism, or claim
the current finite savings establish a subexponential recurrence.

## Previous result: permanent color-one cuts in the costly foreign powers

The [query-cost audit](../../query-costs-and-barriers.md) attributes every
baseline operation to its owning recursive query, subtracting direct
children to avoid double counting. It reproduces every saved hard-code
work counter. Powers longer than 100 sweeps consume 74--80% of literal
gate work. The recurring horizon 435 is traced to the exact prefix code
C(O_16)=(436,...,451), not a newly discovered temporal scale.

The accompanying all-width theorem combines the known three-cell color
with local contact propagation. Color one keeps cut 2 absent. The first
balanced cut beyond it is consequently permanent; its prefix is silent,
with no proper contact except the first cell. The block's integer
contact lattice is saturated of rank two, regardless of occupancy.
Recognizing this shield needs only a coordinate scan. This extends the
known silent-wave contact structure but does not construct its endpoint.

Every color-one query in all three hard jobs occupies a whole such
block; there are no proper-barrier power queries or color-one code
queries. Their exclusive gates total 4862022, 442545, and 442420.
Therefore directly integrating the new shield recognizer supplies no
smaller factor on these observed requests. The marker events and visits
are already trivial. Every proper-prefix completion within such a block
has duration at most one; an independent power identity is required.

Exact representative width-26 and width-34 powers are retained with
independently checked endpoints. Their 435-step intervals reach
occupancy ten, outside the existing cap-four kernels. Repeated literal
states cover only 12--13% of the gate work in long powers; this diagnostic
does not support returning to state-cache tuning. The complete small
transition audit covers 2985 color-one inputs among 6917 Catalan states
through width nine. Seventeen tests pass with the two existing engine
suites. Fresh scalar verification costs 518276 sweeps / 23710455 gates;
observer work and storage are separate and explicitly capped.

Next target: an exact endpoint transformation for whole color-one
blocks, or a transformation of their surrounding return computation
that avoids constructing those powers separately. Require overlap with
the saved hard sources and a parameterized construction bound. A
fixed-horizon compiler, further shield recognition, or a new easy silent
family alone does not meet that target. The permanent-cut and lattice
theorems are valid detour results; the original subexponential counting
objective remains open.

## Previous result: exact analytic prefix powers, without a canonical speedup

The [analytic-profile construction](../../analytic-profiles.md) recognizes all
phases of the cap-four silent waves in linear coordinate work. For each
of three backgrounds, a unit difference gives at most two returning
phase candidates; an interval of valid splice positions handles the
outward phase without scanning all temporal phases. The known contact
shape makes each block endpoint the first balanced cut of length at
least three, so arbitrary concatenations of waves and primitive silent
three-cycles can be parsed in O(n) coordinate work.

The resulting recognized class has polynomial-bit-time exact periods,
arbitrary powers and all initial marker profiles, from an explicit word
without a supplied decomposition or phases. A recognized prefix can
also be separated from an arbitrary suffix: its exact power is built
directly and the remaining power query has smaller width. Full block
markers are silent; a balanced first-cell marker loses one singleton
at time one. These profiles use no expanded ordinary orbit. Tiny
erodible tails of width at most five have separate exact table kernels.

Six new tests and 31 with related suites pass. The audit repeats the
baseline's complete small domains, both cut policies, 35 cold canonical
attempts, three hard codes and three huge-power controls. All 33
completed canonical counts and all three hard codes match references.
Both width-69 runs still hit the record cap. Recognition is checked
on 14,352 wave phases and all 6,917 Catalan states through width nine.
A width-10,000 arbitrary-phase product with period 58,915,244,968 is
powered at a 101-digit clock without literal sweeps, using the proved
closed formulas; a smaller long control has independent factor replay.

The matched hard codes save just 215 sweeps and 236 local gates. Their
selected work rises from 58,906,834 to 62,260,912. There are no recognized
silent-prefix matches in these three code workloads; the 92 analytic
power answers and twelve code answers all concern the tiny tails.
Failed recognition costs remain charged. Completed large canonical
controls likewise show no counted-work improvement. Unlike the previous
contact-trace replacement, this implementation changes the recursive
schedule, but its matched cases do not cover the costly computations.

Retain the all-phase recognizer and exact restricted power tool. Close
this known-family integration as the current speedup attempt. Do not
make miss-cache tuning, cap increases, or another unrelated family of
fast paths the next step. First identify the expensive erasure/code and
power requests that actually occur in the saved hard jobs, then seek a
transformation of those requests with recognition and construction paid.
The general contact conjecture and original counting objective remain
open; this restricted nonerodible class does not redefine success.

## Preceding detour: contact products and a proved bounded-occupancy case

The [contact-product theorem](../../contact-product-lattices.md) gives an exact
integer generating set for independent periodic factors of periods p,q,
with p+q-gcd(p,q) rows instead of lcm(p,q). CRT witnesses prove both
inclusions. At coprime periods the row lattice is the fibre product over
the common full-cut coordinate, its rank is r_1+r_2-1, and its ambient
quotient is Z plus the two factor quotients. In particular torsion adds
directly and saturation is preserved. Equal-period factors can retain
phase correlations, so the coprime formula cannot be used indiscriminately.

Using the existing cap-three normal form gives an all-width contact-
lattice classification. If m>0 silent blocks use d distinct phases and
the erodible tail has width k, the rank is (k or 1)+min(d,2). With no
silent blocks it is k. Explicit coordinate equalities and one possible
sum constraint define the entire saturated lattice, with at most seven
basis rows and O(n) coordinate construction. The cap-four silent waves
instead have exactly the two contact rows e_n and e_n+e_1, so their
rank is two even though their periods grow as 3n-8.

The integer contact conjecture is now proved on the entire erodible
occupancy-cap-four class, using its existing all-width classification.
Every one of the 28 cycles has an explicit contact minor of determinant
+1 or -1, including the width-twenty example. This is stronger than the
period-versus-width inequality already visible in that classified table.
A counterexample to the general lattice conjecture must reach occupancy
at least five somewhere on its ordinary cycle. A cap on the initial
state alone does not supply this promise.

Six new tests and thirty with related suites pass. The audit checks
all 28 minors independently, 5,092 cap-three normal forms and a width-
10,000 control, 84 physical products, and 37 silent waves. A further
width-347 product has period 53,000 and rank twelve; its two supplied
factor words give 1,052 generators without replaying that full period.
The existing finite cap-four classification certificate is reused with
all eight source hashes verified, and its cost is separately recorded.

The general nonprime erodible contact-lattice conjecture remains open.
Independent products are especially tractable because their left
boundary is silent; an erodible cycle has no nonempty silent prefix.
Thus this decomposition does not automatically act on the canonical
orbit. Do not replace the missing physical argument with a larger cap
classification or a larger contact census. The prospective general
reduction must handle interacting prefixes and their shared time phases.
The original counting goal remains unchanged and unfulfilled.

## Preceding result: exact recursive contact traces, without a cost improvement

The [contact-trace construction](../../contact-traces.md) completes the proposed
replacement of eager marker arrays. Shared temporal words support exact
next-hit queries, time slicing, repetition and spatial products. Proper-
prefix jumps construct ordinary contacts from a smaller erasing prefix
and a driven suffix. Cropping at queried full-marker events constructs
erasure traces. Physical consistency follows from those exact recursive
moves, not from the insufficient local binary-contact rules.

Nine new tests and 40 tests with related suites pass. The charged audit
checks every contact row of codes and powers for all 2,055 states through
width eight under both cut policies. All 33 completed cold canonical
controls and the three saved hard codes match exact references. Both
width-69 counters remain incomplete: the largest-cut variant hits its
500,000 live-node cap, and the near-half variant hits the 200,000 record
cap. Neither returns a guessed period.

For fixed input, policy and cache setting, the replacement preserves all
recursive scheduling decisions and literal sweeps until a cap interrupts
one engine. This follows because the schedule depends only on endpoints,
horizons, full-prefix deletion times and shield certificates. Every
completed paired control confirms the same calls and scalar work.
On the three hard codes, explicit stored event coordinates fall from
22,264 to 5,808, but 1,818,124 trace nodes are created and selected work
rises from 58,906,834 to 67,656,386. Fewer event coordinates do not imply
less memory after including the trace structures. Large completed
canonical controls also use more counted work.

Close this direct representation replacement as the current speedup
attempt. Do not make cap increases or interning tuning the main next
step. Retain the exact tool for a future return transformation that
actually reduces scalar construction or the number of recursive calls.
No subexponential bound or general compression obstruction follows.

A worthwhile independent continuation is the contact-lattice detour:
find a physical argument for the residual integer rows on nonprime
erodible cycles, or an actual erodible counterexample. The ordinary
smaller-sweep projection already fails, and binary contact constraints
alone admit phantom histories. Work on a new mechanism, not a larger
census. A proof of the general period-versus-width statement would be
a useful mathematical result even without a pulse-counting speedup.

## Preceding result: faithful contact histories and all-phase erasure clocks

The [contact observer](../../contact-observer.md) gives a positive observation
theorem independent of the integer contact conjecture. An erasing prefix
of length k loses a cell at the next sweep exactly when the ordinary
output has a balanced prefix of length k-1. Its deletion code therefore
uses n-1 successive next-contact queries, followed by an automatic last
deletion. The established inverse-code rules reconstruct the input.
Contact snapshots through H(x)-1 distinguish any erodible x from every
other same-width Catalan state. The primitive contact period equals
the full state period, unlike the terminal-only observer.

For a supplied p-phase contact table, a dynamic program computes all p
erasure times in O(np) arithmetic table work and O(p) scratch entries.
Input construction remains explicit. A separate polynomial-time-in-the-
table-size realizer decodes the unique candidate, checks every contact,
and requires closure. Partial budget results remain inconclusive.
Six new tests and 25 with the related suites pass. The audit checks
all 68,630 erodible phases through width twelve, all 2,444 complete
codes through width nine, and fresh full clock tables at widths 35,
50 and 69. It charges the ordinary histories and independent references.

The residual-matrix attempt did not give an ordinary smaller sweep:
clipping at the minimum largest balanced cut already fails on the
width-four period-five erodible cycle. The known full/stopped controlled
projection explains the failure and is not a new result. There is a
new reason to retain physical consistency: period-four binary contact
words of width 4+8r obey the necessary local contact and terminal rules
for every r, yet are unrealizable. At width six another such word has
integer index two. Valid deletion codes at each phase separately also
do not suffice; the decoded states must match the stated contacts and
successive ordinary sweeps. The contact-lattice conjecture remains open.

The subsequent recursive contact-trace experiment above implements the
proposed next-hit replacement and charges its construction. It is exact
but more costly on the saved workloads. The explicit-table result here
remains useful independently; it does not give a fast period counter.

## Preceding detour: contact lattices and the period-versus-width question

The [contact-lattice theorem](../../contact-lattice.md) supplies a unimodular
minor on every erodible cycle containing a prime state. The largest
proper balanced prefix can decrease by at most one per sweep. Between
a terminal-one phase and a prime phase it must visit every length,
giving triangular contact rows. Their integer span is Z^n, over every
field they have rank n, and only the full-width constant survives as
an additive invariant of balanced-prefix indicators on that cycle.
The period lower bound p>=n was already known on this prime class;
the integer-basis statement is the new structural result.

The stronger **integer contact conjecture** says that every erodible
cycle has row lattice Z^n, including cycles with no prime state. This
would imply the still-unproved p>=n bound for all erodible states and
exclude infinite-width erodible families at fixed period. For a
terminal-visiting cycle with m equal to its minimum largest proper
balanced cut, the proof always gives a unimodular minor of size n-m.
Eliminating it leaves an exact integer quotient problem in m columns.
No smaller Snaperz dynamics producing those residual rows is yet known.

Five new tests and 18 tests with related suites pass. The charged audit
covers all 3,707,851 states through width fourteen in 39,332 cycles.
All 2,106 erodible cycles have integer index one, including 765 without
a prime. Fifty-nine of sixty larger sample runs also certify a full
basis; one width-69 run remains inconclusive at the 5,000-sweep cap
with observed rank 68. These runs represent 51 distinct inputs, of
which 50 are certified. A sampled full basis proves the whole orbit's
lattice claim without giving its period; a deficient partial basis
does not refute the conjecture.

The next concrete question is whether the residual integer rows admit
a smaller dynamical interpretation, or whether a structured nonprime
cycle disproves the conjecture. More finite-domain enumeration is not
the main continuation. This detour neither computes the long erasure
clocks nor establishes a subexponential counter. The initial review of
the known ternary half-sweep found no new long-wait reduction; do not
present that existing correspondence as a new counting construction.

## Preceding result: canonical loop-map sparsity and a short-tail readout

The [canonical loop-marker theorem](../../canonical-loop-markers.md) settles
the proposed realization detour in a useful direction. Any orbit containing
a prime kills all proper erasing markers within one lap. On the canonical
orbit the full marker is zero too, except possibly at the final n-1 phases.
Writing h=H(R_n), s=p_n-n+1, there are exactly e=max(0,h-s) nonzero loop
maps, at phases s,...,h-1. Their excess erasure clocks over p_n are
e,e-1,...,1. In particular every canonical phase erodes within p_n+n-1.

The canonical completion cycle has one point exactly when p_n-h<=n-1.
This can be recognized from one computed root completion: if its endpoint
equals A^(-j)R_n with 0<=j<=n-1, then p_n=h+j and its terminal count is
already v_n. The final j sweeps are silent. The complete implementation
reuses its seed in the general completion-cycle fallback when the test
fails. Twelve of 42 controls use the exit; every observed match has j=0.
No existence claim is made for a nonzero matching offset.

Five new tests and the two related suites pass. The audit checks all
290511 states through width twelve, every canonical phase through width
thirty, selected larger clocks, and 42 complete counters. The gate cost
of the failed tail tests slightly exceeds the aggregate gate saving on
these controls; width 50 and width 69 retain their long queries. This is
an exact structural result and a limited early exit, not a faster general
canonical counter.

On the full domain every Catalan-monoid map on up to four labels is
realized, and a silent period-three product family realizes 2^m ranked
maps at width 8m. Those states have easy powers. The canonical orbit has
at most 2n-1 ranked loop shapes, so another unrestricted shape census is
not the next main task. The needed progress is a construction of elapsed
clocks and deletion times inside weighted queries. The full objective
remains an exp(o(n)) exact counter or a sufficiently general impossibility
theorem; neither has been established.

## Preceding result: recursive closure with erasure profiles

The [erasure-profile construction](../../erasure-profiles.md) completes the
proposed interface: smaller powers carry deletion histories for every
initially balanced prefix. Those histories propagate through idle gaps
and singleton arrivals, allowing the full erasure-code query itself to
use completion jumps. Nonerodible prefixes supply certified silent splits.
All recursive queries have strictly smaller width, and the uncapped
evaluator terminates. A discovered loop's marker map is an order-preserving,
decreasing transformation, hence belongs to the classical Catalan monoid.
Its stabilized map gives the largest shielded prefix below each label.
This is a proved structural connection, independent of counting speed.

Six new tests and the complete-domain audit through width eight pass for
both cut policies: 2055 states, 870 erodible codes and 1185 shield witnesses,
with 8220 full-profile comparisons per policy. All three saved hard code
inputs complete without supplied clocks. Their 510550 total erasure ticks
are constructed using 479610 literal sweeps and substantial profile work.
This breaks exact code-clock conservation, but the saving is small.

Thirty-three canonical counter runs complete correctly; the two width-69
attempts hit the 200000-record cap after more literal sweeps than p_69.
Width 50 takes 471400 sweeps with largest cuts or 427017 with near-half
cuts, versus p_50=439822. The large completed counters are slower in the
single-run Python diagnostics. Near-half cuts reduce recursive depth at
width 69 to seven without controlling the total computation.

Preserve the exact closure and monoid result. Further cache-policy work
is not the main target. A useful continuation must identify a realizable
family of long profiles with a small description, or prove a bound on
the number of distinct profiles generated on canonical inputs. A new
algebraic or tree-based detour is appropriate if neither is concrete.
The proposed realization detour is now addressed above: the canonical
restriction is strong, while general silent products give exponential
diversity. General realization at larger chain sizes and unbounded
stabilization length remain open. For a fixed ordinary state all loops
are multiples of its primitive period, so their maps form only the cyclic
submonoid generated by that period's marker map.

## Preceding lead: separate assembly from deletion-time discovery

The [proper-prefix completion counter](../../prefix-completion-jumps.md) now
uses only smaller erasure-code and ordinary-power queries for each
nonprime excursion. A surviving proper balanced prefix certifies that
the interval cannot skip a prime state. This gives exact first-prime
returns and full canonical counts, including a version that handles
silent prime cycles. All 2056 prime returns through width nine and 42
canonical controls pass independent checks.

The cost separates sharply: scalar steps plus new code-construction
sweeps plus reused code clock equal p_n, while suffix reconstruction is
additional work. At width 50, checkpoint reuse reduces code construction
to 147018 sweeps, but total literal work is 439906, versus p_50=439822.
At width 69 the default still costs 1141047 sweeps. The full ablation
does not establish a fast counter. Preserve the jump identity; another
cache-policy refinement is not the next target.

The proposed enrichment by erasure profiles is now implemented and proved
above, including closure on nonerodible foreign suffixes. The measured
recursive work confirms why strictly smaller widths alone are not a
runtime bound.

The [assembly theorem](../../completion-from-deletion-code.md) replaces a
weighted completion's full ordinary power by n arrivals into a growing
closed suffix and ordinary powers at widths below n. Its arrival times
are the source's deletion code. Endpoint, clock, and terminal count are
preserved exactly. The first empty-suffix wait contributes only to the
clock; later gaps can use paid suffix-cycle discovery.

At width 50 the 366482-sweep completion assembles in 1932 literal sweeps
from its supplied code; at width 69 the completion with the same clock
assembles in 764 sweeps. This conditional saving is real, but generating
each code still takes 366482 erasure sweeps. Across 42 complete counters,
code extraction takes 3616993 sweeps and assembly adds 136927. The
literal extraction work remains exactly p_n+H(R_n) per input length.

For a valid n-event code, the next gap after k events is below C_(n-k),
while the suffix cycle has period at most C_k. Replaying the smaller of
the gap and the discovered cycle gives a 2^n poly(n) conditional assembly
bound. This is exponential, and it excludes input-code construction.
Six tests and an audit of all 2444 erodible states through width nine,
plus complete canonical controls through forty and at fifty and sixty-nine,
verify the implementation with all work charged.

The next scalar construction target is the final erasure clock plus
sufficient deletion-gap data. For endpoint and parity, each gap modulo
twice its current suffix period suffices; those moduli depend on earlier
suffix states and need their own paid certificate. Full counts require
more information. Look for an actual clock/residue transformation on the
saved hard inputs. A supplied code, an uncharged period catalogue, or
another short outer query list does not resolve the remaining long waits.

## Completed residue step: paired erasure on the even sector

The [paired-erasure theorem](../../paired-erasure-clocks.md) proves
d_(2i)=d_(2i-1)+1 and d_j=j+x_0 modulo two for every erodible even-sector
source. In particular H(x)=x_0 modulo two, without trajectory evaluation.
The phase-normalized two-step erasure map is K=A^2 followed by deletion
of a terminal (2,0). It closes on the already-known staggered
Fuss–Catalan domain. Paired completion assembly uses K powers and the
arrival operation z -> K((2,0)||z), preserving clock and terminal count.
The closure also sharpens the supplied-code assembly bound to
(27/4)^(n/4) poly(n), approximately 1.612^n poly(n). After k paired
deletions, the next gap is below F_(m-k), while the suffix K period is
at most F_k, where F_j=binom(3j,j)/(2j+1) and n=2m. Discovering those
periods is included. Constructing the code and the number of completion
queries remain separate costs.

This computes all the one-bit deletion residues and reduces the code to
n/2 paired times. It also proves that every all-one erasure time is odd
and that H(R_n)=n modulo two at every width. The paired times themselves
remain the hard data: the two canonical width-six states (2,1,1,1,1,0)
and (2,0,2,0,2,0) have the same head but H=10 and H=8. Do not extend the
head rule to modulus four or to arbitrary odd-width states.

Six new tests and the complete sector audit through width twelve verify
the transition identity on 1772 staggered states and the finite code
and completion claims on all 716 erodible sector states. The old even
sector and ternary-tree description are not rediscovered claims. K is
not the ordinary Snaperz map at half the width; its canonical width-four
physical example has K period three, versus ordinary width-two period
two. A further reduction must retain the changed map and domain.

Keep the exact parity rule and paired representation. The current
implementation still performs the same physical erasure sweeps, so a
next algorithmic result must compute a nontrivial paired clock or higher
residue without that replay. More parity controls alone are not the
next milestone.

## Completed detour: completion rotation and prime-state anchors

The [rotation theorem](../../completion-rotation.md) identifies completion
phases with a finite invariant set of a monotone degree-one circle map.
Every completion cycle on one erodible ordinary orbit has the same
coprime pair (q,w): q completion steps and w ordinary laps. If r such
cycles exist and b_* is the minimum number of nonempty balanced prefixes,
then r*w<=b_*. The proof packs their cyclic erasure markers into the
available balanced-prefix lengths. Also H(x)<=b(x)*p for each state.

A prime Catalan state has only the full balanced prefix. Its ordinary
cycle is either entirely silent, or erodible with H(prime)<=p. In the
latter case it has one completion cycle winding once, and B(prime) is
already on that cycle. This extends the canonical synchronization
argument to noncanonical cycles with an explicit prime witness.

The complete-domain audit through width twelve checks all 475 erodible
cycles among 5496 ordinary cycles. It verifies the lifted marker cycles,
not only their computed winding ratios, and finds a sharp winding-three
example at width twelve. Four new tests and the two related suites pass.

The saved width-42 and width-48 foreign jobs have prime witnesses after
1664 and 70968 sweeps. From those witnesses, the new counter constructs
completion cycles with eleven and five steps, whose clocks sum to their
primitive periods 228794 and 540550. Searches and all completion clocks
are charged; this broadens the proved domain but does not accelerate the
hard waits. Keep the prime certificate when a future recursive family
produces foreign erodible states. Constructing clocks, rather than another
finite winding census, remains the algorithmic target.

## Preceding lead: a synchronized completion cycle

The [completion-cycle theorem](../../erasure-completion-counter.md) turns the
marginal readout into an actual weighted return map B(x)=A^H(x)x.
Start at a=B(R_n), then follow B until a returns. A cyclic erasure marker
must span the whole state at every root visit, synchronizing all initial
marker trajectories. This proves that B has a unique canonical directed
cycle and that its lap has clock exactly p_n, with terminal count v_n.
The root itself need not be assumed to lie on that completion cycle.

The lift t+H(A^t x) is nondecreasing, with jumps equal to the positive
marginals. Its image has exactly k_n points. The synchronized B cycle
uses q_n<=min(k_n,floor(p_n/n)) of them, grouping consecutive marginal
weights into actual ordinary intervals. Width 35 has q=30 versus k=32;
widths 50 and 69 each have q=3. The three width-69 clocks are 318688,
366482, and 439841. The initial anchor query is additional construction
work and is excluded from the period sum.

This is a substantive change of interface: it needs no positive-support
tests or supplied orbit chart. Six new tests and a full-cost audit check
117 erodible cycles and 42 canonical controls. Generic erodible cycles
do not have the winding-one guarantee: (3,0,0,2,0) has period five but
a fixed completion point with clock ten.

The next constructive target is the weighted B query: full ordinary
endpoint, erasure clock, and terminal parity. A rule must close on its
produced completion states and include all construction work. Merely
computing H or observing a short B cycle is insufficient. The literal
counter takes p_n+H(R_n) sweeps, whereas direct parity counting takes
p_n. Keep its constant-state-storage implementation as an exact baseline;
do not present the small number of expensive calls as a runtime bound.

## Preceding lead: concentrate the period on positive erasure delays

The [marginal-clock theorem](../../erasure-marginal-clock.md) assigns
omega(u||1)=H(u||1)-H(u)>=0 and zero weight off the terminal-one
section. The local identity 1=H(x)-H(Ax)+omega(Ax) shows that its
sum is the period of every erodible ordinary cycle. The known canonical
state J_n=U_(n-1)||1 contributes exactly H(R_n); other positive states
account for the nonnegative period excess. This changes the readout
from a count of all section visits to a sum over potentially fewer
surviving erasure delays.

At width 50 there are three positive events among 71,672 section visits.
Their weights are 70,968, 366,482 and 2,372. For a positive source u||1,
the weight is the erasure time of G^H(u)(u||1). The three verified
residuals have widths 48,50,50; the first two are exactly the old hard
deletion jobs and the third is R_50. The same-width residual prevents
claiming an automatic recursive dimension reduction.

Keep the identity and the distinguished-state constructor. The next
substantive target is to construct positive successors, residuals, and
the parity of intervening terminal visits without enumerating those
visits or treating H as free. Individual weights are not physical return
durations, and the number of positive events does not give terminal
parity. A finite sparse chart supplies no uniform support bound.

Every positive residual at width n>=3 begins (a,0,0) with a>=3 and
has erasure time at least five. This gives the uniform but only
constant-factor support bound |Q intersect S_n^+|<=floor(|Q|/5).
A width-six source has weight five, so the input width itself is not
a valid lower bound on each positive weight.

Seven new tests and a charged audit cover all 117 erodible cycles through
width ten and canonical widths 1--40 and 50. The diagnostic constructor
still traverses each full lap and pays for all prefix erasures. The
theorem is useful progress on the readout; a subexponential construction
remains unproved. Do not substitute a larger sparsity benchmark for an
actual new successor or residual transformation.

## Completed detour: all-width erasure plateaus

The [unary cascade certificate](../../all-one-erasure-plateaus.md) proves
`H(O_n)=H(O_(32 floor(n/32)))` for every n>=32. It constructs the
complete 475-step erasure endpoint as X followed by repetitions of a
32-cell word B. All 32 initial widths in each block have merged by
that time. The corresponding stopped-sweep endpoint adds a root pile
of size 9 through 40. This is a genuine all-width transformation after
the sixteen-cell pile reversal, on the erasure/stopped process.

The fixed-time constructor uses the existing binary sweep as a verifier
of an endpoint identity. Its 64-configuration unary walk costs 60,296
binary transitions; no hidden canonical orbit labels are supplied.
Seven new tests and 645 independently computed endpoints pass, with
all construction and validation work retained separately.

This settles a weaker, uniform version of the observed plateaus.
The stronger claim that H(O_n) depends only on floor(log_2 n) is now
disproved by the follow-up below. The reduced state X B^(h-1) still has almost the original
width, and its future erasure time is unknown. Keep the identity as a
tool. A constructive next step must produce the next coalescence scale
from the preceding description with controlled work, or accelerate a
later return of the repeated-block state. Increasing cascade depth
literally would pay for the elapsed time again. Ordinary period and
physical pulse counting remain separate unsolved obligations.

## Follow-up: a moving boundary breaks the dyadic recursion

The [front calculation](../../erasure-front-counterexample.md) proves that
224 is the first failure of the proposed dyadic plateau law:
H(O_128)=H(O_223)=439773, but H(O_224)>=20000172. Widths 64--223
have already erased at the first time; widths 224--319 have instead
coalesced into a nonempty 172-cell state. This does not identify the
end of their eventual plateau. The uniform 32-cell law is unchanged.

For any Catalan source, all balanced-prefix erasures can be tracked
by ordered lengths k in one evolving state y. After z=A(y), update
k to k-[z_(k-1)>0], merge equal lengths, and record absorption times.
The proof is a boundary-gate calculation. This supplies an exact
description of the moving boundary, with linear coordinate storage;
literal propagation still pays for every elapsed sweep.

The all-width inequalities T_n>=H(O_n) and, outside n=2,4,
p_n>=H(O_n)+n-1 connect that boundary to the actual target. The
surviving 172-cell state at time 20 million therefore certifies
p_224>=20000395 and T_224>=20000172. Independent Python boundary
checks, a standalone long C++ replay, six new tests and forty canonical
controls verify the implementation, with full costs retained.

Do not pursue a recurrence based only on powers of two or periodic
bulk size. A useful successor must advance the driving state and its
moving boundary together without replaying the hard wait, or return
to an ordinary canonical transformation. Extending the numerical
survival bound alone is not the next milestone.

## Completed detour: classify all bounded-three cycles

The [bounded-three theorem](../../bounded-three-cycles.md) classifies every
ordinary cycle whose occupancies remain at most three. Its primitive
period is in {1,2,3,5,6,15}; its unique normal form consists of silent
three-cycle blocks of arbitrary width followed by a tail of at most
five cells. The leading triple forces either a three-sweep boundary
pulse, which passes or permanently stops, or a five-sweep signal that
cannot extend past the fifth cell. This proves the all-width converse
without a temporal-period catalogue.

Keep the resulting O(n)-coordinate recognizer and arbitrary-time power
constructor, including exact terminal counts. The class is a regular
language, and the unique decomposition gives rational state and cycle
generating functions. Seven tests and an independent audit through
width thirteen check the implementation on 1,033,411 Catalan states;
large-width power and coefficient controls check the arithmetic too.
The underlying period-three blocks and small tails were known; their
exhaustion of this occupancy-bounded domain is the new theorem.

This completes a mathematical detour, not the original counting goal.
For n>3 the canonical root is outside the class. Its simple phase
construction therefore does not solve the hard interacting wait.
The cap-four question posed here is now partly resolved by the next
detour. Continue to use an actual reduction in long-return work as the
milestone for the main algorithmic branch.

## Completed detour: cap-four waves and permutation orders

The [cap-four wave theorem](../../bounded-four-waves.md) gives an explicit
silent cycle of every width n>=5 with primitive period 3n-8. Add one
unit to the head of a primitive three-cycle block and append a zero.
A phase boundary crosses that block to the right, then reflects as
one extra unit returning left. A closed formula supplies the endpoint
at every time. The unique occupancy-four phase proves primitivity.

Independent products have least-common-multiple periods. A mapping
from supplied permutation cycles, using at most four times their total
degree in width and discarding only the power of three from their
order, connects this family to Landau's function. Its maximum period
at total width N is exp(Theta(sqrt(N log N))). An elementary explicit
subfamily already gives exp(Omega(sqrt(N))) without prime-distribution
results. Thus the cap-four domain has no polynomial period bound,
although these witnesses themselves have efficient exact powering.

Six tests and an independent charged audit cover 127 widths and a
5,450-cell product with a 315-bit period. Construction traverses no
component or joint cycle; the separately charged checks replay the
short components. Arbitrary phases require supplied component
boundaries; phase-zero products can be parsed in linear coordinate
work. This is not a recognizer for the full cap-four domain.

The detour is complete. Its periods are foreign to the canonical
erodible cycle because every component is silent. Do not treat the
Landau upper bound as a bound on all cap-four or canonical periods.
The interaction question has the partial constructive answer below.
A larger independent-wave catalogue would not resolve its remaining
packet or canonical-coverage problems.

## Constructive follow-up: one wave/suffix return

The [wave/suffix theorem](../../wave-suffix-return.md) replaces one interacting
interval by two smaller power queries. For a k-cell three-cycle
background carrying one extra head unit and an arbitrary m-cell
deficit-one suffix, compute A_m^(k-3) on that suffix. Its head a is
absorbed by the wave; apply A_(m-1)^(2k-2) to the remaining suffix.
After exactly 3k-5 source sweeps, the background returns to phase
zero with packet mass a+1 at its head. The suffix starts with zero
and the computed smaller tail. The two terminal counts add exactly.

The deficit domains are invariant, and the reference constructor
charges cycle discovery for both smaller queries. Its source
background can remain symbolic; explicit endpoint expansion costs
linear coordinate work. Six tests and an independent audit check
18,498 complete source intervals. A 1,008-cell control returns the
correct endpoint and 1,198 terminal visits with 65 suffix gates,
compared with 3,015,965 source replay gates. This is one interval,
whose clock is linear in background width, not a complete counter.

The returned packet can equal the whole suffix width m. The arithmetic
packet extension below now handles its next excursion under a long
background promise. Appending further ones does not simply double periods:
at background width four, tails 0,10,110,1110 give 7,15,31,33.
Do not extrapolate the first three or hide the larger-packet dynamics
inside literal source powers.

These complete inputs are still in the noncanonical color-one sector.
Using the local identity inside a canonical computation additionally
requires a certified inactive incoming boundary for its entire clock.
The closure is now supplied below, and the subsequent canonical
coverage audit establishes both valid odd-width examples and an
even-width exclusion. Extending a suffix catalogue alone would not
resolve its remaining guard cost.

## Closed packet family: complete periods with a small controller

The [packet-return theorem](../../packet-return-counter.md) handles arbitrary
packet mass h when k>=h+2. The outgoing packet forms a train of h-1
twos. On collision it absorbs the current suffix head a, then injects
h-1 units into the suffix and returns as one packet of mass a+1.
The exact clock is 3k+h-6, and this is the first positive return to
the entire packet section. Endpoint and terminal count use two long
ordinary suffix powers, one collision sweep, and h-1 injected sweeps.

If k>=m+2, every subsequent packet satisfies the same promise. The
closed controller domain has C_(m+1)-C_m states. Summing its first-return
clocks and observations gives the complete primitive source period
and terminal visits in 16^m poly(m,log(k+1)) bit work, including all
shorter cycle discovery. No literal source sweeps or free power oracle
are hidden in this bound. Explicit source expansion is optional.

At fixed m the controller depends only on k modulo a finite suffix
permutation order L_m. The complete period is affine on each such
residue class; terminal counts are affine along the same classes.
The two-packet period is 6k-9. For a three-packet root it is 6k-8 at
odd k and 12k-17 at even k, within the stated background promise.

Seven tests and a charged audit cover 24 complete controller domains,
14,583 controller states and 2,190 source-cycle checks. Every intermediate
source phase is checked for premature section return. Independent
suffix-order certificates and complete small source cycles verify a
compact k=10^100+7 computation whose period is 30k-45 and whose terminal
count is 12k-18; construction uses 115 suffix sweeps and 450 gates.

This completes the arithmetic packet closure subtask. The counter is
subexponential in physical width when the suffix is sublinear, but
the complete inputs are color one and therefore noncanonical. The
canonical suffix question has now been tested below. Further counts
from the solved foreign family do not finish the original goal.

## Canonical packet coverage: quiet-boundary transfer is limited

The [coverage theorem and audit](../../canonical-packet-coverage.md) show that
at even canonical width every positive even coordinate after the head
has a zero immediately before it. A packet section begins (h+2,2,0),
so none can occur anywhere. If an arbitrary phase of a closed packet
cycle is a canonical suffix, its incoming boundary must interact by
the next packet-section visit. Recognition at other phases therefore
does not evade the obstruction to a complete quiet excursion.

Odd canonical widths do contain complete guarded packet returns. A
width-35 entrance supports three returns over 48 sweeps, preserving
the exact count of 24 terminal visits. The complete scan at widths
6--35 finds 893 candidates, of which 230 are safe, covering 1,762 sweep
positions. Sixty-nine safe returns change the packet mass. Six new
tests and a charged independent audit verify recognition, first-contact
rejections, endpoints and terminal counts. The local sector lemma is
checked on all 3,544 sector states through even width twelve.

The scan costs 415,828 full source sweeps; candidate guards cost 3,625
prefix sweeps, and the safe packet constructions cost 704 smaller tail
sweeps. In particular, the guard for a successful T-step return still
uses T literal prefix sweeps. The existing literal-prefix accounting
barrier is unchanged. Close the inactive-boundary transfer attempt as
the main route: a new construction must handle incoming interactions,
use another background compatible with canonical structure, or pursue
a different induced map. Another catalogue expansion does not address
either this all-even-width exclusion or the guard cost.

## Incoming wave absorption and complete even-sector exclusion

The [incoming-wave calculation](../../wave-arrival-absorption.md) supplies
an exact rule beyond an inactive boundary. A wave of period p=3n-8
absorbs a prepended singleton precisely at phase zero or positive
phases congruent to one modulo three. Its new width is n+1 and its
new phase is explicit. Arbitrary supplied waiting gaps need only
modular arithmetic. For a packet X(k,h,z), q arrival--idle pairs give
X(k+q,h,A^(2q)z), with duration 2q and the exact shorter terminal count.
No k>=h+2 promise is needed for this input identity. Compact evaluation
uses one charged suffix power, rather than q growing source sweeps.

A moving-cut constructor applies the rule to real prefix deletions.
Canonical controls at widths 29 and 33 absorb two incoming cells each,
advancing 11 and 23 sweeps with 11 and 23 terminal visits. Prefix event
times remain literal and charged; the construction does not accelerate
those waits. Eight new tests and thirteen dependency tests pass. The
fresh audit checks 15,845 wave phases, 18,048 explicit driven schedules,
8,574 packet input blocks and a compact 10^100+7-pair control.

More decisively, the whole closed packet family has an all-phase
even-sector obstruction. For k>=5, the first five coordinates of every
phase fail both good-pair alignments, by the outgoing-train and returning
packet formulas. The proof covers every suffix and packet mass under
the closure promise k>=m+2. A separate 357,481-phase audit supports it.
The only remaining k=4 domains have 29 states; exactly four words are
pair-compatible, namely the two eligible five-cell wave phases with
an optional final singleton. Each receives an immediate incoming
contact in an even canonical computation, and the input changes its
color so it leaves the packet family.

This closes all-width transfer through the same background, including
arbitrary phases and the new incoming-growth identities. Retain the
proved identities for odd-width local use and as a mathematical result.
The next construction needs a different state family compatible with
the even canonical sectors; test that necessary condition before
developing its long-time rules. Do not enlarge this solved packet
catalogue or treat a supplied arrival schedule as a free prefix clock.
The general counting objective remains open.

## Completed native detour: cap-four even-sector periods

The [cap-four sector theorem](../../sector-bounded-four.md) proves A^12 x=x
for every even-sector state whose full ordinary orbit stays capped at
four. The only primitive periods are 2, 4, 6 and 12, and all occur.
A four-cell head calculation forces the first three coordinates; a
three-cell continuation propagates that constraint through a closed
set of 112 boundary profiles. Every recurrent local path is checked,
without assuming the unknown physical period. This is an all-width
computer-assisted proof, independently verified using flux equations
and transitive closure.

The resulting recognizer and exact-power counter use at most twelve
physical sweeps and O(n) coordinate work. A fresh partial-graph census
checks all 97,359 capped aligned inputs through width eighteen; six
tests and a 12,000-cell arbitrary-time control pass. An injective Dyck
encoding gives at least C_m native primitive four-cycles at width 12m
and unbounded prefix height. It uses the previously known surplus-one
four-cycle buffer, rather than claiming that buffer as new.

This detour is complete. No even canonical cycle at width above four
is in the class, because its root has occupancy n. Keep the recognizer
as a tool; a larger cap-four catalogue is unnecessary. Native periods
thirty and sixty already occur at cap five. The
[finite-witness follow-up](../../sector-cap-five-witnesses.md) adds period
eighteen and a silent product of period 180, disproving the tentative
period-sixty bound suggested by scans through width twenty. These three
interacting examples share the same six-periodic three-cell head. Its
exact incoming suffix flux is (1,0,0,0,-2,1), with the pull and pair masks
retained. One six-step suffix return has period three, five or ten.

The fresh audit verifies every component phase, all 180 product phases,
and all driven-suffix transitions. No unbounded cap-five period family
or uniform upper bound has been proved. Continuation windows through
six cells fail the simple local forcing test; that does not rule out
other certificates. A 3,360-input nearby template probe supplies only
the known eighteen-cycle. Do not continue enlarging the full cap-five
census or that failed template as the main next action. The substantive
next question is an exact recursive construction for the forced-suffix
return map, or a different native interaction rule. Neither the theorem
nor these counterexamples solve the canonical counting objective.

## Dilation sections: exact coordinates, unresolved return clocks

The [weighted dilation construction](../../dilation-sections.md) covers the
canonical root at every width, including odd and prime widths. With
N-1=kr+s, use block widths (1,r,...,r,s), omitting a zero remainder.
The resulting checkpoint section is exactly C_(k+1), with one additional
bit when s>0. It therefore has C_ceil(N/r) or twice that many states.
The weighted mass DP checks this exact cardinality independently.

The explicit encoding E_(r,z), with a supplied binary terminal word z,
satisfies E_(r,u) E_(q,v)=E_(rq,D_r(v)||u). Induction of returns to these
nested sections preserves endpoint and adds the physical clock and
terminal count. Earlier marker bits remain part of the state. This
constructs a parameterized family of induced maps, but gives no fast
method for evaluating their clocks. Ordinary lower sweeps are not a
replacement: homogeneous dilation already crosses ordinary lower orbits
at reduced width four. The cap-five driven-head shortcut likewise moves
from an ordinary fourteen-cycle into an ordinary six-cycle in thirty
capped source sweeps.

Nine tests and an independent audit through width forty verify these
claims and every implemented canonical return weight. The audit gives a
reason to stop treating checkpoint compression itself as the next gain:
at N=39,r=6, the eight canonical checkpoints all lie on the initial root
expansion. The final gap is 705,934 out of 705,972 total sweeps. All
1,583,139 construction sweeps across the audit are literal and charged.

Keep the exact smaller Catalan coordinates and nested encoding theorem.
Do not enlarge the census, claim a subexponential algorithm from its
section-size bound, or pursue a still smaller checkpoint set by default.
A continuation must transform an actual long gap into cheaper queries
with a controlled total construction cost. Otherwise pursue a different
interaction or algebraic route. The main goal remains unachieved.

## Terminal-cap detour: a mass-independent recurrent domain

The [maximum principle](../../terminal-cap-maximum.md) proves that on any
ordinary periodic cycle, max_t x_i(t) <= max_t x_(i+1)(t)+1. It also
holds under prescribed physical head flux of zero net sum and at most
one per tick. A terminal cap b therefore bounds width-w recurrent
states by the staircase box of size (b+w)!/b!, regardless of mass and
input period. For a silent block this is the domain of permutation
inversion codes, with mass equal to inversion number. This is a counting
connection; no standard permutation dynamics has been identified.

The precise new ingredient relative to the earlier symbolic suffix
counter is this mass-independent domain, which includes surplus blocks.
Weighted composition of partial maps is already established machinery.
The new evaluator recognizes permanent legal capped forcing and gives
exact endpoints and terminal occupancy sums under a supplied acyclic
input program of g nodes in O(g w (b+w)!/b!) state operations, with
integer costs included separately. The right boundary must be inactive;
the terminal cap alone does not justify removing its gate.

The eighteen-cycle's twelve-cell downstream module has mass sixteen,
input (1,1,0,0,0,-2), cap one, and three input-block returns. A primitive
one-cell input with 10^100 idle ticks demonstrates compression using
443 summaries and four leaf sweeps. These supplied-driver results do
not construct the interacting canonical input. In the canonical suffix
domain the previous Catalan bound is already smaller than this box.
Nine tests and a separately charged audit cover 27,131 arbitrary-mass
ordinary states and all 409,113 silent-box candidates through width nine.

Retain this completed theorem and evaluator. The fixed eighteen-cycle
module does not give a general clock multiplier by inserting silence:
twelve-period input fails its required drain at time 29, and eighteen-
period input violates cap one at time 31 before a later drain failure.
A canonical application still needs a cheap actual boundary constructor
and a proof of the right-boundary condition. Another large phase table
or silence-padding search is not that constructor.

The separate conjecture that silent mass is at most floor(w^2/4) is now
disproved by the [delay-cell theorem](../../delay-cell-families.md). An ordinary
width-thirteen nine-cycle has mass 43 and remains terminal-zero.
The earlier census through width nine is still correct. The unforced
head must attain one, sharpening the proved silent upper bound to
1+(w-1)(w-2)/2 for w>=2; no replacement sharp capacity is asserted.

The exact new interaction rule is a cell receiving the frontier
(-d,1^d,0), with its required head d at phase zero. Its occupancy word
(d,0,(d+1)^d) shifts the entire frontier by one tick. An arbitrary chain
therefore shifts a verified receiver's phase by its length, without
changing the clock. Each added cell increases conserved mass by d.
At d=7 a nine-step width-eight receiver produces silent nine-cycles of
every width w>=10 with mass 7w-48. The receiver costs nine sweeps to
verify; middle cells need no temporal replay. At d=1 the mechanism
specializes to the already known period-three background.

This is an exact spatial transformation under a concrete periodic
boundary promise. Every complete constructed cycle is noncanonical:
its total mass is at least p+d, while its head never exceeds p. The known
three-cell invariant also has chi=1 at every leading H||h phase, ruling
out even a finite occurrence at the canonical left boundary. A larger
receiver catalogue cannot overcome these exclusions. Keep the local
rule as a tool; a canonical application needs an internal region and a
different prefix certifying the signal without replaying the interval.
Eight tests and an independent scalar audit cover 5,250 local phases,
129 complete family cycles, and 96 nonsilent observation controls.
An additional normalization cell takes (-d,1^d,0^q) to the dense pulse
of amplitude d+q-1 at the same temporal period. Its proposed use after
the native six-step three-cell head gives eta=1 at all six phases, so
the known four-cell invariant excludes that leading application too.
The general local identity passes 8,800 independently checked phases.
More fixed-period capacity tables or ordinary whirling recognition are
not the main next action; the latter comparison was tested extensively.

## Nonlinear Perron-Frobenius connection: recurrent unit-increment maps

The [new application](../../unit-increment-period-obstruction.md) separates
two uses of the ARRIVAL unit-increment property. A least-fixed-point
map on guesses need not reproduce source dynamics. A bounded autonomous
recurrent simulator does, and classical nonlinear Perron-Frobenius theory
imposes a period restriction independent of its numeric coordinate bounds.

The self-contained finite-box proof places all periodic states between
two fixed points, proves sum preservation there, and makes the recurrent
set a distributive lattice. The map permutes its join-irreducibles in
antichains of size at most k, hence every recurrent period divides
lcm(1,...,k). A fixed readout reporting canonical root visits indefinitely
therefore requires k at least the largest prime power dividing p_n.
This covers nonlinear global updates and nonlinear readouts, with
arbitrary persistent auxiliary state and a transient. It does not rely
on earlier linear-rank, affine-register, or additive-queue assumptions.
The general period phenomenon is established literature, not claimed new.

Seven tests and an independent audit exhaust 2,303 small unit-increment
maps. Fresh canonical replays at eight widths cost 2,474,824 sweeps and
verify, for example, k>=201661 at n=35 and k>=219911 at n=50. These are
finite necessary dimensions, not an asymptotic canonical lower bound.
Reusable pair-gate encodings for every mass through M need k>M/2, even
when their finite coordinate bounds and maps depend on the supplied mass.

Do not pursue low-dimensional recurrent unit-increment replay without
checking this divisibility criterion. The actual one-shot ARRIVAL
fixed-point route remains open: it still needs a new monotone guessing
interface and a cheap evaluator, beyond the raw queue counts and arrival
times already ruled out. Nonlinear state-dependent return maps need not
have unit increments and remain outside this result. The main counting
objective is still unachieved.

## Main algorithmic direction: exact reductions and algebraic cancellation

The latest structural detour is the complete
[erodible cap-four classification](../../capped-erodible-four.md). It starts
from the unresolved full cap-four wave domain but uses the erodible
contact promise to obtain a finite theorem: exactly 28 nonempty cycles,
715 states, maximum width twenty, and maximum primitive period 53.
The width-twenty cycle has period 43; absence at widths fourteen through
nineteen does not propagate by itself. A conjectured width-thirteen cutoff
was explicitly rejected by this larger example.

The proof constructs successive capped prefix graphs with one arbitrary
right neighbour. Every physical erodible cycle projects into a cyclic
SCC that touches surplus zero at every retained cut. Discarding components
without those contacts is sound at every depth. At depth 25 no component
survives; exact terminal closure at smaller widths gives the complete
catalogue. The independent verifier reconstructs all edges, checks SCCs
by two-way reachability and an acyclic quotient, and recomputes contacts.
It verifies 865,010 candidate vertices across the finite certificate.

Six tests, complete independent Catalan enumeration through width twelve,
and literal erasure and long-power checks for the catalogue pass. The
catalogue supports exact endpoint/time/terminal-count queries after fixed
715-sweep initialization. This is a finite-domain constructive theorem,
not a canonical count or an escape-time bound for transient capped phases.
Close this classification rather than enlarging its census. The full
cap-four domain remains unclassified; the main algorithmic milestone
below is unchanged.

The [capped-window follow-up](../../capped-window-bounds.md) tests whether long
low-occupancy intervals could supply the missing jumps. The known I_16
response gives sharp all-width bounds for every cap b<=16, attained on
the width-seventeen canonical cycle. The initial expansion contributes
exactly b-1 capped prefix states, the autonomous 436-phase part is fixed,
and every affine response coordinate increases or stays fixed with the
absorbed payload. Thus payload one maximizes every possible capped run.
The bounds at caps 3,4,8,16 are 5,11,29,466.

An independent local certificate gives the five-state bound under just
chi=eta=0 at every width >=4; with chi alone, six-cell prefixes give the
sharp fifteen-state bound. Both graphs are DAGs, with independently
verified decreasing ranks. These are temporal consequences of known
invariants, not a new invariant search. Five tests and 8,496 exact
first-exit query controls pass, with all literal work exposed.

Close the proposed cap-sixteen bulk shortcut: at least ceil(p_n/467)
canonical states exceed that cap in the first sixteen cells. Processing
each of them literally retains a constant fraction of source steps,
even if all capped gaps are handled for free. This is period-relative;
it assumes no exponential lower bound on p_n. Exact transformations
through large-piston events and separately guarded internal blocks are
outside the restriction and remain the constructive targets.

The subsequent [quiet-boundary detour](../../quiet-boundary-locality.md) tests
whether arbitrarily padded pulse-driven memory can replace literal waits.
A three-cell toggle and a five-cell three-cycle do retain their state
through any idle padding. But a fixed background with zero head has a
capacity barrier at its (d+1)-st zero whenever cumulative input stays
below d. All affected cells lie before that barrier, at distance at most
2d. A zero-net quiet return has at most binomial(d,m) possible prefix
states, where m is its initial prefix mass. This proves that the tested
budget-two toggles cannot propagate through arbitrarily many fixed cells.

The same proof gives an exact supplied-input evaluator with state bound
C_(2d+1), independent of the background width. It preserves endpoints,
elapsed time and terminal counts, with head-drain demands and grammar
construction work exposed. Six focused tests, 133,360 scalar barrier
factorizations and 132,804 input/background controls pass. A supplied
10,004-cell computation of roughly 10^200 sweeps uses twelve local sweeps,
882 grammar metadata nodes and 1,331 summaries. This is not a canonical
acceleration: the incoming program and its budget must already be known.

Close the fixed-background cascade search at bounded cumulative input.
Do not expand the quiet-state catalogue to obtain longer spatial
transmission; the theorem forbids it. Interactions on oscillating
backgrounds and symbolic large-piston reductions remain possible, but
need an actual composable boundary or a reduction of canonical return
work. The goal is still an exact canonical counter, not a larger family
of externally driven examples.

The [oscillating-background follow-up](../../oscillator-chain-returns.md) now
supplies two exact local first returns on five-cell three-cycle chains:
`0w -> 1w` with clock 23 and `10w -> 01w` with clock 297. Complete constant
prefix trajectories certify permanently inactive outgoing gates during
each interval, so arbitrary suffixes are powered independently and all
relative phase bits after the rewritten prefix are retained.

The full binary phase families through seven blocks have been exhausted,
with independent scalar replay and section recognition. Their maps agree
under bit truncation through depth six. The apparent counter doubling
fails at seven blocks: the last two bits have identical flip guards, so
their XOR is invariant and the level has two 32-cycles. Their physical
periods are 535,463 and 910,564. Do not extrapolate an all-width odometer,
an exponential period lower bound, or an all-width compatible phase map
from the first six levels.

The two proved rewrites handle 24 of each cycle's 32 returns but only
2,744 physical sweeps. The unresolved `11w` branch holds 532,719 or
907,820 sweeps. A useful next transformation must act inside this branch
and reduce its exact clock computation; another short-prefix phase
catalogue or endpoint-only theorem misses the cost. These leading
prefixes have chi=1 and cannot themselves be canonical. Any successful
recursion also needs canonical coverage before becoming a main route.

A [fixed-cut audit](../../oscillator-chain-returns.md#a-fixed-cut-attempt-inside-11w)
now tests the obvious implementation inside `11w`. At the 15-cell cut,
`1100`, `11000`, and `110000` require respectively 10,108, 6,135, and
23,853 nonzero boundary contacts in clocks 20,230, 13,313, and 55,429.
Distinct prefix states remain comparable to those clocks. Every flux is
checked against independent full-state mass changes. These finite
controls do not support sparse-contact acceleration or a larger literal
prefix cache. Keep the coupled reduction open, but require a transformation
that spans several boundary interactions; do not merely enlarge this
event catalogue.

The [tree-contraction detour](../../gate-contraction-sign.md) gives an all-width
global invariant without a cycle search. Contracting a positive gate pair
to its combined occupancy minus one is a bijection between its local
cycles and lower Catalan states. The cycle over y has length y_i+1.
Multiplying their signs yields det(A_n)=(-1)^((n-1) C_(n-1)), negative
exactly at powers of two greater than one. Aggregate local cycle counts
are explicit binomial coefficients, and the terminal-signed sweep has
determinant +1 for every n>=2. Five tests, all local gates through width
ten, and all 290,511 Catalan states through width twelve pass.

This is a completed structural detour. The product of the local
characteristic determinants is not the characteristic determinant of
their composition. In particular, the explicit sign and terminal twist
must not be mistaken for an evaluator of the canonical root resolvent.

## Completed payload detour and the surviving compressed-event question

The [record-maxima theorem](../../payload-record-maxima.md) gives a complete
normal form for physical payload histories, including transients.
Only the interval through the largest visited piston position can
merge. All physical cycles above a supplied base cycle, their transient
basins and exact settling depths follow. A constant-size summary also
retains exact terminal counts, so supplied concatenation programs and
large repetitions can be evaluated without replay. Five tests and
independent functional graphs on 23,712 states verify the formulas.
Constructing the base history is still a separate problem.

The [sweep-surgery theorem](../../payload-sweep-surgery.md) proves
P_n=D_n A_(n+1) with D_n idempotent. The changed arrows are explicitly
labelled by C_(n-1). Their first-return map therefore gives an exact
weighted section for A_N on C_(N-2), retaining R_N as the label R_(N-2).
The safe partial payload maps have at most two surviving low inputs,
plus an identity tail. They compose in constant arithmetic work and
locate the first exceptional step in a supplied compressed height
program. The endpoint, clock and terminal count are all retained.

Six further tests and all 2,055 section edges through source width ten
pass. Canonical controls through width 24 also verify exact readouts.
The reference constructor builds a full A_(N-1) cycle per new query.
Sharing those cycles fixes repeated work but provably recovers exactly
the old full-cycle catalogue. At even widths it still requires at least
p_N-1 states, and at every width at least ceil(p_N/N). Width 24 builds
17 lower cycles with 79,609 states for 93 section returns and p_24=942.
Do not enlarge this catalogue experiment: its cost is now understood.

The surviving question is whether the required height history and base
endpoint query admit a compressed recursive construction that avoids
complete smaller cycles. A smaller-period oracle alone is insufficient,
since the event query uses the order of the height increments. The new
section is not the original smaller sweep: H_4 already fixes both C_2
states whereas A_2 exchanges them. Require a closed parameterized family
or a demonstrated reduction inside an unconstructed long history before
claiming algorithmic progress. The functional-graph and payload results
remain worthwhile completed detours independently of that open problem.

The [ordinary-extension follow-up](../../ordinary-payload-extensions.md)
classifies every ordinary cycle compatible with deletion of its payload.
A last-piston fall cannot be followed by a stay. This forces a unique
active compatible lift exactly when the varying-height cycle has even
maximum-run lengths. The induced binary-word operation has only one
persistent pattern, 110110..., explaining the known infinite silent
three-cycle extensions and the two successive period-five tail lifts
without imposing an occupancy cap.

All compatible extension chains preserve the seed period or double it
once. A nonpersistent seed with terminal gap d and a available active
steps has exact maximal extension depth 2d+a; a constant-height seed has
depth 2d+1. Every descendant family has an explicit rational counting
function using Q=1+z+2z^2, with 1/(1-z) only in the persistent case.
Odd seed periods have separate exact period-p and period-2p counts.
The infinite active chain has a closed rotating 0,1,2 coordinate tail.

Seven tests and independent ordinary graphs through larger width eleven
verify all 1,039 compatible cycles, including the absence of additional
lifts. Actual extension trees check the coefficient formulas and exact
finite depths. This completes another structural detour; compatibility
excludes the canonical changed arrow at every width at least three.
Do not treat these extensions as a canonical period amplifier, or their
cycle-word criterion as a cheap membership test. A constructive counting
continuation must transform computations that cross the changed arrows.

The [canonical root extension](../../canonical-root-extension.md) now resolves
the case with exactly one changed source. The run criterion is exact:
a single positive terminal run always qualifies; otherwise the first
and last runs must be odd and all internal runs even. The period becomes
`(1+(v_n mod 2))*p_n+1`, and the new terminal word is zero followed by
inclusive cumulative parity of one or two copies of the old history.
A two-state transducer compiles this transformation in O(g) integer
work on a supplied g-node concatenation program. Construction of that
input history is still charged. The resulting polynomial identity is
a discrete antiderivative over F_2 with its phase fixed by the root.

This handles actual canonical computations. Two terminal visits at an
even width give both next periods and histories explicitly, explaining
the 30,31,32 and 466,467,468 triples. Seven tests, 2,721 abstract ramp
walks and all canonical cycles through width forty verify the guard,
first exceptional source and eight successful larger histories.
The word-level proof gives a six-step upper bound. The kernel theorem
below strengthens it to an exact all-width list and a longest chain of
four extensions.

Keep this conditional counter and the finite-field integration identity.
Do not continue the polynomial recurrence after its guard fails, or
infer canonical authenticity from the compressed run test. The next
constructive target is a return with multiple changed sources and an
equally explicit transformation of its clock and terminal history.

The [unimodal return-kernel theorem](../../unimodal-return-kernels.md) now
provides an exact all-suffix construction: one terminal run of length L
at width R+1 gives the normalized family F_(2R-1,L-1), with a proved
first-return clock and full terminal sum, including a one-cell residual.
It recovers every existing arithmetic family through a single structural
argument and gives p_19=936 with two smaller section returns despite
175 changed sources in the physical cycle.

The kernel class is now completely exhausted: R belongs to
{1,2,3,4,8,16}. For nonzero residues modulo sixteen, the quiet sixteen-cell
blocks prevent the descending last pile from reaching the head. For
R=16h>=32 a finite repeated-block certificate proves the same descent
reverses at time 444 from the all-one state. Fixed boundary carries prove
the identity at every h; this is not an extrapolated width census.
As consequences, the canonical one-run widths n>=2 are exactly
2,3,4,5,9,17; the successful root-only extension sources are exactly
2,3,4,5,8,9,16,17. The longest chain has four extensions.

Ten tests, independently checked finite gate certificates, 1,590
literal first-return checks and 48 complete canonical counters pass.
The same certificate supplies an exact first positive terminal-one
return from O_n at every width: the clock depends only on n modulo
sixteen and belongs to {1,2,6,16,436}. The endpoint has a fixed-size block
and repetition-count representation. This computes a genuine canonical
initial jump at arbitrarily large n, but not subsequent section returns.

The existing R=16 formula is therefore the largest member obtainable by
this independent-prefix/descending-pile kernel mechanism. Stop searching
for larger kernels of that type. The next constructive target must
survive the pile reversing direction, or use a different section.
The theorem does not exclude every possible algebraic realization of
F_(d,q), other clock models, or a general subexponential counter.

A concrete next entrance is equation (9) of the kernel proof:
U||V^(h-1)||(9,0^8) at width N=16h+1, h>=2. It is reached from the
canonical root at time N+442 with 436 terminal visits. The next rise is
known exactly. The later section-sampling investigation certifies its
eight-sweep continuation to terminal one and identifies the endpoint
with the already known F_(31,435) root return at N+450. This provides
no new reduction beyond sixteen cells. The subsequent long return
computation remains unresolved.

The [native delay-line detour](../../native-delay-line.md) supplies a concrete
long transport rule in the even sector. A six-phase driver, arbitrary
number of delay cells, and four-cell receiver form an exact cap-five
clock. Binary two-unit deficits travel independently until the first
reaches the driver. Every six sweeps removes one positive-site rank;
the endpoint and elapsed time are direct arithmetic, and terminal visits
are zero. This handles repeated active boundary contacts with no source
history construction. Six tests and 66,573 independently replayed
patterns pass, including a width-4,010 long control.

The existing I_16 certificate excludes the whole family from canonical
membership using its first four coordinates. Treat this as a detour,
not evidence of canonical coverage. The driver collision is now resolved
through first escape: three following deficit bits give a delay of
4, 6, 8, or 9 sweeps. A finite prefix-cone and boundary-flux certificate
proves the table for every length. The full first-exit endpoint costs
linear work, including at most nine explicitly charged collision sweeps.
Every nonempty pattern escapes cap five, so these long intervals do not
establish cap-five full-cycle periods. Further work needs a family closed
under larger occupancies, or a transport identity on canonically admitted
states; a larger bit-pattern or period catalogue would not supply either.

The [first reflection theorem](../../native-reflection.md) makes a further
constructive step for a single deficit. At k>=24 divisible by six, its
head-arrival state transforms in exactly 6k sweeps into a new ten-cell
head, k/6-1 new-clock blocks, and a ten-cell receiver. A front crosses
the old clock, the receiver scatters it into excesses two and four,
and these return left at thirty sweeps per block. Their arrival phase
cancels the length parameter, giving a fixed twelve-sweep final collision.
An affine certificate proves the packet-transport identity for arbitrary
nonnegative amplitudes, not just the observed two and four.

The endpoint and terminal count are direct arithmetic and repeated-word
construction; all local proof and independent replay work is charged.
Five tests and 45 complete excursions through delay length 288 pass,
plus a width-4,810 control. The new boundary words B and T are explicitly
retained. Iterating the old input rule on them would be wrong: this is
one full reflected interval, not a primitive-period formula. The next
closure question is the interaction of B and T through the remaining
clock, with its construction cost included. Canonical coverage is still
excluded, so do not promote this detour to the requested counter.

A bounded continuation now follows X_120 through time 2,040. At the
proved endpoint time 720, the original delay interval has a run of
nineteen W blocks; by 2,040 none of its aligned six-cell blocks is D, W,
or the third two-cell-shifted clock. The archived scalar replay uses
997,560 gates. This only rejects persistence of that small aligned clock
library in this example. It does not prove unbounded complexity or rule
out a larger closed family. Do not continue by treating B and T as mere
phases of the original input boundary.

## Algebraic detour: local charges and extension across mass

The [local-density theorem](../../local-density-conservation.md) proves that a
uniform spatial sum of arbitrary nearest-neighbor densities, conserved
by the one prescribed sweep on all Catalan states, is total mass times
a constant. The pair density is mass plus a telescoping discrete gradient,
over any abelian coefficient group. This uses only M(M-1)+2 explicitly
constructed Catalan probes through mass M; it is neither a fixed-degree
polynomial search nor a requirement that every gate separately conserve
the observable.

For real densities, a probe defect bounded by epsilon implies that two
equal-mass words of mass m have charge difference at most 14m epsilon.
This bounds uniformly almost-conserved local scores. It does not address
average-case prediction, nonconserved false-positive filters, nonlocal
invariants, boundary terms, or width-dependent features.

The longer-window experiment has a constructive explanation too. Every
compact mass-M cycle fitting in r cells defines an exact support-r charge
on all finite words of mass at most M: count anchored windows belonging
to the cycle. This observable is simply membership in a translated copy
of that cycle when total mass is M. Four such charges explain completely
the rank deficits at (r,M)=(3,4),(4,6),(6,12). At the next mass in each
case, independent exact rank certificates leave only mass and gradients.
Thus no choice of new density values can extend these charges on all
finite words over F_2, Q or R, and none can be an all-width Catalan
conservation law over those fields.
Each zero extension already fails on a genuine Catalan transition with
one extra unit. An exact invariant on an entire bounded data domain can
therefore fail to represent an extensible law, not just overfit sampled
transitions.

Seven tests and the independent scalar/window/rank audit pass. Keep
cross-mass extension as a discovery check. The finite rank results alone
do not extrapolate to all support sizes or occupancies. The missing uniform
argument is now supplied by the following theorem, without larger cutoffs.

## Completed classification: all uniform finite-range additive laws

The [all-range theorem](../../all-range-local-conservation.md) proves that every
uniform finite-range additive conservation law for the prescribed sweep,
on all Catalan states at all widths, is a multiple of total mass. The
density is arbitrary and nonlinear, and the coefficient group can be any
abelian group. Modulo telescoping gradients, there is just the mass charge.

The new ingredient is a prefix-transfer identity, not a shared-gate
linearization or extrapolation from finite rank. Normalize the density
to vanish whenever its first coordinate is zero. Comparing (1,b,z,u)
and (1,b,z,v) transfers any dependence on the last coordinate to a new
prefix (b+1,0,y). A transfer can occur only at a carry of one, and it
adds at least one leading zero to the tail. After at most r-1 steps the
dependence vanishes. Induction on support gives the all-range result.

The proof also supplies a finite bound: conservation on all finite words
of width at most r+1 and mass at most M+r(r-1)/2 forces the density to
have mass normal form through mass M. Adding 2r+3 to this cap suffices
when using only Catalan probes. A constructive witness procedure follows
one nonzero defect through the support reductions. It uses polynomially
many exact density queries and keeps a possibly enormous Catalan endpoint
as a short prefix followed by zeros. A width-10^100+25 control uses ten
source gates and no full-state materialization.

Eight tests, 9,006 independently reconstructed coefficient identities,
32 sharp transfer-length controls, and 911 replayed counterexamples pass.
This settles the uniform additive-local-invariant branch. Do not reopen
it by increasing the support or searching other moduli. It also restricts
local embeddings into systems with additive local charges: every such
charge must pull back to a multiple of mass on the image. Nonlocal,
boundary-dependent, width-dependent, canonical-only, and nonconserved
quantities remain possible; the canonical counting objective is unchanged.

## Completed extension: nonlinear autonomy and a sharp profile threshold

The [autonomy theorem](../../local-autonomy.md) closes a larger learned-summary
interface. If one uniform additive finite-range summary Q admits an exact
update Q(A_n x)=F_n(Q(x)) on every C_n, then Q is a multiple of mass.
The maps F_n may be arbitrary nonlinear functions and may depend on n.
Thus the new result does not assume conservation, a linear latent update,
or a small output dimension.

Two new ingredients establish this. First, the prefix transfer works
with a formal additive automorphism T: each transfer multiplies the
remaining difference by T, and injectivity kills it after at most r-1
steps. Second, autonomy on the finite Catalan domains induces a bijection
on each summary image. The separated Catalan embedding makes the update
well-defined on equal-mass finite words. Separated concatenation forces
that update to be additive, and group completion supplies T. This proves
the nonlinear statement without assuming the update was linear initially.

The complete zero-padded r-window profile also has a sharp fixed-width classification.
For every n>=r+2, moving one singleton between positions r and r+1 behind
a head of n-1 gives identical input profiles and different output profiles.
At r=n-1, maximum-mass windows give at most two candidate states, and the
Catalan inequalities prove only one can have the profile. Larger windows
contain the entire occupied word. Hence full profiles are autonomous
exactly when they retain all Catalan states; an explicit table remains
exponential. Sparse storage and implicit updates are different cost models.

Six tests and independent audits check 9,006 formal twisted identities,
the separation and finite-factor lemmas, 1,176 explicit collisions, and
164,997 reconstructions of all Catalan states through width eleven.
Keep the distinction between the two theorems: the summary result uses
one common density across widths, whereas the complete-profile collision
is already a fixed-width obstruction. Neither excludes an arbitrary
nonlinear coarsening of a profile or a canonical-only summary.

This completes the autonomous additive-local-summary detour. Enlarging
its window or changing its nonlinear predictor is not a new counting
construction under these assumptions. The earlier weighted return clocks
remain unresolved; further work needs additional boundary or history
information, nonlocal structure, or a direct aggregate constructor with
its actual construction cost included.

The user's algorithmic direction is to pause the main filter/automaton search
and try exact transformations of long return computations. Keep the
existing seventeen-cell recognizer and score certificates as tools. Do
not continue refining their obstructions as the default next action.

A bounded attempt must construct a transformation preserving endpoint,
elapsed physical time, and terminal-one parity, and account for the cost
of constructing it. The desired outcome is a recursively controlled
family reducing the full canonical problem, including odd widths. An
isolated identity or a smaller outer iteration count is insufficient.

The [even peak contraction](../../even-peak-contraction.md) is an explicit
input-dependent alternative to the failed straight-line natural-clock
language. Delete the rightmost peak on the alternating even sector and
merge only R_n with A_n R_n. A parity test selects a full sweep or a
sweep stopped at the last occupied coordinate of the reduced state.
The clock is one except for a single two-step edge, and the terminal
observable is [head odd and terminal coordinate one]. This gives a
proved reduction from p_n to a cycle of length p_n-1 on one fewer cell.

Every foreign reduced cycle is even; only the canonical cycle is odd.
For the explicitly signed successor matrix M this yields

    det(I-zM)/det(I+zM)
      = (1-(-1)^epsilon_n z^(p_n-1))/(1+(-1)^epsilon_n z^(p_n-1)).

The valuation difference at z=1 gives the sign, and the appropriate
leading-coefficient ratio gives -(p_n-1)/2. This is an algebraic target
with small final output, not a determinant algorithm. The matrix domain
and individual determinant coefficients can be exponentially large.
Any continuation must avoid constructing them or enumerating their cycles.
Another admissible continuation is recursive induction of the conditional
map itself, retaining the extra information required by further deletion.
The next deletion is already many-to-one, so unique lifting cannot simply
be repeated. Neither continuation has a complexity bound yet.

The explicit lower-cycle atlas is not that constructor. At every even
width the canonical orbit has p_n-1 distinct ECO parents, so materializing
their lower cycles already costs at least that much. The bounded probe
expands 941 parents into 79,609 states at width 24 and exhausts 300,000
states at widths 30, 31, and 35. Stop that enumeration direction rather
than increasing its cap. Twenty-five tests and independent physical and
matrix checks support the new transformation and the scoped cost claim.

The [modular determinant audit](../../modular-determinant-readout.md) now
resolves the readout requirement and checks the cancellation's novelty.
A two-phase root contraction produces exactly the same odd-cycle
identity for every signed permutation, including ordinary Snaperz at
odd widths. Schur elimination gives an explicit fractional-linear
equivalence with the original root resolvent. Do not treat the mere
existence of the determinant ratio as a special integrable structure.

An explicit finite extension of Z/5^K, with O(n^2)-bit elements, permits
exact extraction from determinant values and first derivatives at a
random regular point. It needs expected constant many determinant pairs,
no discrete logarithm, and no potentially enormous leading Taylor
coefficients. The arithmetic is implemented and audited, including
supplied common zeros of order 2^80. Those supplied polynomial controls
do not construct an implicit Snaperz determinant.

Close the readout subtask here. The constructive requirement is now
an exp(o(n))-cost elimination or composition rule for the implicit
operator over this specified ring. Explicit matrices, complete cycle
factorizations, and generic resolvent renaming remain insufficient.
Alternatively, continue a recursive conditional-map construction with
its actual endpoint, clock, and observable. At the next peak deletion
the fibre over R_(m-1) has all m ordinary ECO children inside D_m at
every odd m>=3. A constant mode catalogue cannot encode this full
fibre, but one integer coordinate uses only O(log m) bits and remains
admissible. No canonical-only fibre lower bound or impossibility for
arithmetic controllers follows from that observation.

The [controlled peak recursion](../../controlled-peak-recursion.md) now supplies
that arithmetic one-step controller. The upper full/stopped choice
vanishes after deleting the rightmost peak; the lower choice is stopped
iff its fibre is at the top. An explicit integer update handles both
upper choices. Iterating deletion gives ordered particles whose spatial
sweep uses a carrier in {-1,0,1}. This avoids a growing explicit mode
catalogue, but retains the full state and still visits every time step.
The checked clock/parity compositions do not reduce construction cost.

Close this bounded representation attempt rather than extending its
catalogue or benchmarks. A stopped run need not converge: P on C_5 has
a three-cycle, inherited from a terminal-avoiding ordinary cycle. The
particle rule has a sharp causal boundary of one mass label per sweep
toward the left, but a constant spatial buffer does not summarize an
unbounded temporal boundary history. Further work in this representation
requires an actual long-block identity with a cost advantage on a hard
canonical control. Without such an identity, switch construction rather
than presenting more local structure as counting progress.

The [quiet-suffix counter](../../quiet-suffix-excursions.md) tests a genuine
long-block extension. It caches an active prefix's no-terminal excursion
and advances a suffix of certified quiet cycles by modular arithmetic.
The same prefix summary applies across different suffix orders; this
reuse is demonstrated at a supplied cut on two actual canonical width-30
inputs; the default longest-suffix chooser misses that cut. Its full
counter produces long jumps with all discovery and atlas costs charged.

The constructor is nevertheless closed as a primary lead. Every cached
duration is at most the number B of literal prefix construction steps.
With Q outer iterations, p_n<=(B+1)Q, so their sum is at least
2sqrt(p_n)-1. This is period-relative and does not assume exponential
growth of p_n. Prefix cycle detection cannot help on these canonical
inputs: a repeated no-terminal prefix state would trap the full system
away from the root. The bounded width-50 control skips only ten of
439,822 sweeps, and includes all atlas and auxiliary costs.

Do not extend this attempt with bigger quiet catalogues, more prefix
labels, or another lookup heuristic. Reusing its block identity requires
a separately derived nonliteral first-event formula or recursive
constructor. Neither the small interface nor a long supplied cache
label meets that requirement. No such constructor has been established.

The [arbitrary-cut follow-up](../../inert-cut-clocks.md) tests a proposed
alternative clock: allow unbalanced factors and seek a rare
first interaction by combining their periods arithmetically. This
does not occur. Isolated suffix head positivity is invariant, so its
phase is irrelevant to the first contact. The left factor alone must
first reach terminal occupancy one or two. Erodibility guarantees a
finite hit; a forever-independent cut would retain a nonempty core.
The literal-prefix B+Q barrier therefore extends to these cuts too.

For the shared width-42 waiting input, all cuts retaining at most forty
left cells permit at most 244 independent sweeps. Only the 41|1 cut
covers the long wait, and its threshold construction performs the same
71,209 source transitions. Its initial balanced cascade has collapsed
into one width-42 queue by time 260. These are charged finite facts
about that entrance, not a lower bound for interacting reductions or
for all later changing cuts. Close independent phase-coincidence search;
the next construction must include actual interactions or compute the
one-factor first hit without traversing it.

The [fixed-order retiming test](../../gate-history-retiming.md) now considers
changing the sweep schedule and its state coordinates before choosing
the independent cut. The earlier conjugacy can be written as layered
inverse suffix sweeps. Its new prefix formula shows that gate i sees
exactly its ordinary history shifted by h_i, where h_0=0 and successive
heights increase by zero or one. A cut after k cells can postpone its
first interaction by at most k-1 sweeps, regardless of how the order
was selected from the input.

The exact optimizer checks 820 cut/height cases on SOURCE_42, covering
every fixed order and cuts 1..40. It discovers the ordinary contacts in
245 sweeps, reads 39 inverse sweeps, and proves maximum first contact
260. The maximizing 16|26 split survives 259 sweeps; its witness
conjugation costs 495 gates. Independent full/product replay and endpoint
decoding verify this block. No long terminal clock is supplied, and the
previous 71,209-sweep comparison is reused with its hashes checked.

The terminal observable is transported exactly: if H is the last gate's
height and Q_H sums the previous H terminal values, then an ordinary
block's count is the scheduled count minus Q_H at its input plus Q_H at
its endpoint. Full-cycle counts agree, so the old midpoint decoder is
unnecessary for complete rescheduled canonical cycles. On the actual
259-sweep block the raw counts are one and zero; the correction is real.

Close a larger fixed-order search for this initial independent block.
The result does not rule out changing cuts after interactions or computing
the same contact clock by a nonliteral method. A continuation must supply
such a constructor; another schedule atlas or the coordinate change alone
would retain the original long computation. Six tests, 16,944 small
state/order checks, 3,360 gate-history comparisons and an independently
enumerated 2,040-order optimizer control support the saved audit.

The [static inventory probe](../../spatial-inventory-bound.md) is a bounded
test of the alternative structural direction. The exact unordered
positive-occupancy/zero-run inventory alphabet has exp(O(n^(2/3)))
elements. If every inventory had exp(o(n)) arrangements on the canonical
cycle, direct simulation would consequently be subexponential. No such
canonical multiplicity bound is proved. This static criterion requires
neither a conserved quantity nor an autonomous quotient, so the older
histogram-factor obstructions do not settle it.

The twelve complete censuses have small canonical fibres, including
maxima six, five and two at widths 35, 50 and 69. Their ambient inventory
alphabets are far larger than the measured orbits. Do not extrapolate
these maxima or expand the census as the main next task. An all-domain
bound is false, and even a canonical dihedral-order decoder fails at
width five. Neither fact excludes a canonical subexponential fibre bound.
The next substantive step in this branch would be a proved constraint
on canonical block order. Without one, retain this as a reformulation
and return to constructing a nonliteral interacting return reduction.
Six tests, all Catalan states through width ten, and independently
replayed complete canonical cycles support the saved finite audit.

The [intermediate shield experiment](../../return-terminal-cocycle.md) is now
closed too. E can turn an erodible input into a shielded state, so the
physical-domain cut obstruction did not itself exclude splitting inner
ordinary powers. The bounded implementation tested that opportunity on
the actual width-42 wait, paying for all small cycles through width eight.
It saves 11,448 gates (about 0.62%) and eliminates no forward sweeps.
Increasing this catalogue would resume the same construction-cost search.

Retain its terminal cocycle for future transformations. For each certified
removal R, the natural E/A/P terminal sum differs from physical visits by
Psi_R(input)-Psi_R(output), where Psi_R sums the R-1 inverse-tail terminal
values. This identity holds with at least two residual cells; the one-cell
convention really fails at width 17. The correction telescopes on full
cycles, so no midpoint replay is required. Endpoint, time and terminal
count are now explicit together in the existing arithmetic family.
Six tests and the saved audit cover 315 physical excursions, the hard
first-event endpoint, and complete counts including widths 35 and 50.

Do not mistake this bookkeeping completion for the missing acceleration.
An accepted continuation must reduce the number of interior states read,
including those used to discover the transformation. A large quotient in
the outer return clock, small-prefix memoization, or more observables
without such a constructor does not meet the current objective.

The [rational-readout obstruction](../../rational-readout-obstruction.md) also
closes the proposed small rational linearization, even with an arbitrary
rational decoder degree and a nonperiodic latent orbit. Exact recurring
root visits force a primitive p_n-th root of unity into the multiplicative
group generated by the eigenvalues. Galois permutation modules then give
D>=q-1 for each prime divisor q of p_n. At widths 35 and 50 this means
201,660 and 219,910 coordinates. Sharp nonperiodic controls attain the
prime bound with a quadratic rational marker; the bound is not D>=p_n-1
for arbitrary composite periods.

Every admitted p also divides
2*lcm(1,...,D)*product_(q prime, q<=D+1) q, at most 2^(6D+4).
Thus fixed dimension cannot work across all Snaperz widths, and D=o(n)
would already imply that direct simulation is subexponential. Do not
promote this to an exclusion of all subexponential-dimensional models:
D=O(n) can accommodate exponential smooth periods. The proof requires
rational update coefficients (or charges the degree of a number field),
an everywhere-defined rational decoder along the visited orbit, and
exactness for all future visits. Finite-horizon learned fits, rounding,
finite fields, and genuinely nonlinear updates have different interfaces.

Stop this linearization branch here. Refining its arithmetic constants
or testing more known periods does not construct the missing long-time
transformation. A new constructive attempt must provide a nonlinear
composition, implicit elimination, or nonliteral first-event rule with
its construction cost, endpoint, clock, and terminal parity accounted for.

The [constant stopped-run reduction](../../stopped-sweep-embedding.md) now
prevents treating P^t on arbitrary Catalan inputs as an easier subproblem.
Two explicit surplus buffers give product embeddings of A_n into both
A_(n+7),P_(n+7) and A_(n+8),P_(n+8); all choices of outer control have
the same effect on these states. Every inner endpoint, unit clock, and
terminal observation is preserved. The two primitive stopped periods
are lcm(4,p_n),lcm(11,p_n), whose gcd is p_n. A specified inner-coordinate
parity on the odd-buffer orbit supplies epsilon_n. The outer terminal
coordinate is always one and cannot substitute for that observable.

This uses the known inert-boundary mechanism with an explicit constant
mass surplus, not a new identification of independent quiet blocks.
Construction is linear in n and costs only 15 fixed buffer sweeps. A
general subexponential stopped period/coordinate-count algorithm would
therefore solve the original objective. This is not an impossibility
theorem for such an algorithm. A solver restricted to actual canonical
entrances or a proved P-root basin remains outside the reduction: the
padded states have a permanent final marker and never enter that basin.
Do not enlarge the buffer catalogue or benchmark more literal stopped
periods; a future constant-control shortcut must establish its additional
entrance promise and exploit it constructively.

The [root-tail reduction](../../stopped-root-basin.md) now identifies an explicit
convergent domain: D_N(u)=u||R_(N-|u|), with P_N D_N=D_N G for the ordinary
erasure map G. Its root-basin promise is exactly erodibility of u.
This includes every canonical terminal-one entrance, by append-one core
invariance, and proves convergence from O_N for every N. It does not
prove that all canonical phases are in this domain or converge under P.

The first erasure event is the permanent drop of the final bit of
P^t(u||1). An exact finite-time bit oracle on this promised basin would
recover the clock with at most 2|u|+1 queries and O(|u|)-bit horizons.
Actual canonical width-69 input at phase 435426 has first event 254160
and stopped absorption time 323103; discovery and both direct replays
are fully charged. Literal stopped absorption takes exactly H_G(u)
sweeps and one more gate per sweep than G. Hence the simpler fixed-point
description has retained the old erasure-clock problem in full.

Close this bounded convergence attempt here. Do not replace the missing
constructor with larger basin tables, fitted all-one collapse plateaus,
or a supplied final root. The next useful step must compute the retained
clocks nonliterally, supply an independently useful stronger promise, or
change the construction. Neither this reduction nor the previous recurrent
embedding proves a general asymptotic impossibility.

The [monomial-model result](../../monomial-readout-obstruction.md) now covers
nonlinear products, quotients, and fixed integer powers, with arbitrary
nonzero real latent coordinates/constants and unrestricted rational
readouts. A recurring period in a positive model must divide the torsion
order of the exponent matrix's multiplicative eigenvalue group. This
inherits the d>=q-1 prime bound without an affine dimension penalty.
For signed models an affine binary sign orbit contributes another clock;
the valid odd-prime bound is d>=ord_q(2). A three-dimensional seven-cycle
refutes extending the positive bound to signs. Both bounds are independent
of decoder degree and allow an infinite latent orbit.

The uniform signed envelope is p<=2^(7d+4). This excludes fixed d across
all widths and makes d=o(n) imply a subexponential physical period; it
does not exclude arbitrary subexponential dimension or prove exponential
period growth. The proof uses S-unit finiteness and Skolem--Mahler--Lech
only as existence results, not as effective clock solvers. Its precise
scope is a recurring rational marker for all sufficiently late times.
It does not address the preceding finite-time root-basin bit oracle.

Close the monomial branch here. The arithmetic audit reuses verified
canonical periods and charges 63 new literal steps only to supplied
monomial controls; it discovers no period. Any next embedding proposal
needs a substantially different update, such as one involving addition,
or a finite-time interface with an actual nonliteral evaluator. Refining
the torsion envelope or extending the control catalogue is not the next
research task.

The [delayed-settling result](../../algebraic-settling-obstruction.md) now
tests uniform algebraic powering against the actual finite-time clock
interface. A rational output of any finite-dimensional algebraic
automorphism cannot become permanently constant after a nontrivial
transient. The proof uses invariance of the forward-orbit Zariski closure
and does not restrict polynomial degree or require a finite latent orbit.
Adding a time coordinate or reversible history registers does not change
that conclusion while the readout remains a fixed rational function.

For nonzero real monomial dynamics the exact transient bound is the
maximum zero-eigenvalue index of the exponent matrix over Q and F_2,
at most its dimension. The rational index alone suffices for positive
coordinates. The real-coordinate restriction matters, and signed and
positive nilpotent controls attain the respective bounds. Thus a uniform
model of the saved width-69 stopped terminal bit needs dimension at least
254160; recovering the full state needs at least its absorption time
323103. The inverse forced-clock latch is covered by the same eventual
constant argument.

This closes only these **uniform all-time** algebraic power models.
Finite-horizon fits and irreversible polynomial updates are checked
escapes, with their clocks explicitly supplied to the controls. They
are not clock constructors. Do not extend the theorem to arbitrary
polynomial dynamics or to a representation built separately for each
queried horizon. The next constructive attempt must obtain its parameters
without solving the original wait first, and must show how its iteration
or aggregate evaluation avoids orbit-scale work. More algebraic-model
restrictions alone do not supply that missing mechanism.

The [polynomial-recurrence attempt](../../recurrence-clock-certificates.md)
now resolves a conditional alternative to uniform algebraic powering.
If a permanent-step trace satisfies a supplied nonzero polynomial
recurrence, its event time is either an unconstrained initial shift or
one plus that shift plus an integer root of the first nonzero coefficient.
Exact root isolation and bounded transition checks enumerate all
compatible clocks in polynomial time in the dense encoding and log H.
Ambiguity is retained rather than resolved by selecting the first root.

The full pulse count can use this interface through the physical flag
that becomes permanently zero at first retraction. A proved recurrence
with a unique compatible finite clock would give T_n directly. However,
every already known clock has a degree-one, order-one certificate. Thus
small representation size is automatic, while a fast proved constructor
is polynomial-time equivalent to computing the clock. The saved hard
clocks in the audit are explicitly preencoded controls, not discoveries.
The sole input-derived family is the old root-cone first event m-1.

Close this readout subtask. Any useful continuation must derive a
coefficient polynomial from a hard state without first observing its
event, and prove that it selects the physical clock. A fitted all-one
prefix gives no such evidence. Polynomial coefficients also cannot
compress a recurring root marker below homogeneous order p_n, regardless
of degree; this is an order bound, not a size bound on binary-encoded
large shifts. Do not extend another recurrence obstruction catalogue or
optimize the root isolator as the next counting step. The unresolved
target remains a constructive long-return transformation or implicit
elimination with an actual cost advantage.

The [exchange-map embedding](../../exchange-sweep-embedding.md) tests another
possible base operation for arithmetic elimination. E=F_(0,0), with
prefixes (2,1,0) and (3,2,1,0,0,0), contains A^2 and A^3 respectively.
Five constant prefix sweeps prove this for arbitrary Catalan suffixes.
The two exchange periods have lcm p_n, and the three-stride internal
terminal trace preserves epsilon_n because it covers an odd number of
ordinary laps. One E-power query also supplies any ordinary A-power,
up to one final sweep.

This uses the existing inert-boundary mechanism to test the new base
operator; it is not an independent acceleration principle. The inputs
are explicitly constructed but are outside the larger E-root cycle.
Do not infer an obstruction to a canonical-only E solver, or to every
parameterized return family, from this reduction. Conversely, a generic
E-period/power routine cannot be treated as already cheap. Literal
traversal of the two embedded cycles uses at least 2p_n injection sweeps.
Do not expand the fixed-prefix catalogue or benchmark larger literal
exchange orbits. Further work needs a proved special entrance restriction
or an actual nonliteral evaluator for the retained dynamics.

The [powered-oracle limitation](../../powered-oracle-counting.md) adds a
separate requirement to any proposed fast-step primitive. A generic
classical period finder needs exponentially many queries even with
arbitrary binary-exponent powers and exact root-orbit membership. The
proof extends Cleve's distributional order-finding bound: on its nearly
full root cycles, membership or sound-filter queries reveal extra
information only on a rare small-cycle label. A polynomial-cost conjugacy
preserves the actual short forward/backward root cones while transferring
this bound to a Catalan universe.

This is uniform hardness over an oracle family, not hardness of the
particular Snaperz map. It gives no lower bound on p_n. Nor does it
contradict the stopped final-bit reduction: an absorbing first-hit flag
retains history that ordinary permutation powers do not disclose. A
known factorized multiple of the period also escapes the generic query
problem, but its construction must be charged. Future power or membership
proposals must explain that additional period-discovery mechanism rather
than assuming fast stepping completes the counter. Keep seeking a
Snaperz-specific constructor; another refinement of the oracle exponent
does not supply it.

The [local-gate group theorem](../../gate-group-obstruction.md) closes a broader
linearization contract without relying on canonical-period growth. At
prime widths the independently applied actual gates generate the full
alternating group or symmetric group on the Catalan states. A shared
linear encoding with arbitrary nonlinear features and decoder therefore
needs |C_p|-1 dimensions over every field. A prime-tail restriction makes
the bound exponential at all widths when the exact root marker or
terminal-one bit is retained; affine models have the same consequence.

The proof's stronger interface is essential: it allows arbitrary words
of local gates. It does not establish exponential dimension for an
encoding of the prescribed full sweep alone. Do not continue cataloguing
finite gate groups or seek only sharper constants. A useful constructor
must exploit its prescribed schedule, use nonlinear updates, or aggregate
the return computation without maintaining this shared linear state.
The canonical period and pulse-count problem remains open.

The [two-sweep theorem](../../sweep-tail-group.md) now substantially weakens that
linear-model contract: only the full sweep A and the tail sweep P are
required as independent operators. Their joint group is primitive at
every width and contains Alt(C_n) at every sufficiently large width.
Consequently a nonconstant common linear encoding has dimension at least
c_n-1 over every field, with the same exponential consequence for affine
updates. This is a theorem about the actual two Snaperz operators and
uses no assumption about p_n. It does not cover the pair A and the
leading-one return F, nor does it cover only the prescribed canonical
composition. Tail P must not be confused with the stopped sweep.

Close this algebraic embedding branch here. Classifying the remaining
small groups or sharpening the eventual threshold is not the next task.
The primary target remains a nonlinear, schedule-specific transformation
of a long return computation, with endpoint, clock, terminal parity, and
constructor cost explicit. A tree coordinate change alone does not meet
that target; an identity must reduce a hard canonical computation without
traversing its long interior first.

The [finite polynomial-group follow-up](../../finite-polynomial-group-obstruction.md)
changes the model substantially: arbitrary polynomial updates are allowed,
but the two ambient automorphisms must generate a finite group. Abboud's
odd-prime theorem, applied to a Sylow 3-subgroup, then gives rational
dimension at least (2/3)c_n-O(log c_n), unconditionally and independently
of canonical period growth. Over a number field, explicit dimension is
charged after restriction of scalars. Arbitrary degree, decoder complexity,
and a finite kernel do not evade this bound.

The finite-group qualification cannot be inferred from finite encoded
trajectories. A constructive counterexample now implements both A and P
in 2n rational coordinates with O(n^2)-size polynomial circuits and
explicit polynomial inverses. Its derivative at the fixed origin proves
infinite ambient order. Thus compact nonlinear embeddings exist, while
compact finite polynomial-group realizations of the shared algebra do
not. Seven tests and a hashed audit validate the construction and its
scope. This lift supplies only one-step evaluation and retains exactly
the physical canonical period; it is not a fast-powering proposal.
Close the finite-group branch. Any use of the infinite lift for counting
needs an actual aggregate or long-power mechanism, not another embedding
or the fact that its circuit is small.

The [global polynomial-power theorem](../../polynomial-power-obstruction.md)
closes the obvious next use of that lift. On an invariant plane its
first data coordinate obeys u_(t+1)=u_(t-1)+(f-g)(u_t), with degrees
deg f=n+1 and deg(f-g)=deg g=2n+1. Consequently the full ambient power
has degree at least (n+1)(2n+1)^t. Binary arithmetic circuits, including
division, need Omega(t log n) gates; the ambient terminal coordinate
and cumulative terminal sum have the same asymptotic obstruction.
Birational coordinate changes do not help if both directions and any
observable decoder are charged.

The general scalar theorem is independent of those particular gate
extensions: any non-involutive permutation of finitely many distinct
real numbers forces deg f,deg g,deg(f-g)>=2 in this reversible lift,
and its exact global t-step map needs at least t+1 gates. Nonlinear
involutions and finite-field affine cycles are verified scope controls.
The theorem does not apply to circuits agreeing only on encoded points;
a known three-cycle illustrates that distinction exactly. An explicit
coordinate-algebra basis still has Catalan size, or p_n for the root
indicator's cyclic span. Implicit quotient calculations remain outside
these bounds, but none is constructed here. Do not optimize the lift's
literal evaluator or global iterate circuits as the next counting task.

The [common-reversal theorem](../../common-reversal-obstruction.md) tests whether
reversing the return problem transfers the successful negative-exponent
padding reduction to the positive canonical family. For every n>=4,
no bijection of C_n can reverse both A and P simultaneously. The same
holds for the first two local gates. This is independent of the form or
cost of the coordinate map and does not assume it fixes the root.

The unique n-cycle of the first gate contains exactly two tail-fixed
points. Reversal must exchange them, forcing a two-period tail state
to map to one not fixed by two tail sweeps. Thus three adjacent parameter
choices already rule out a uniform sign-negation identity for P^d A^q E,
even with arbitrary fixed input/output transformations and a changed
exchange factor. The argument fails at the endpoint requirement, before
clock or parity reconstruction is considered.

Close this shared-reversal bridge. Actual word inversion remains valid,
but it reverses factor order and inverts E; it does not produce the
family to which the padding theorem applies. A coordinate map for one
parameter pair or a restricted return section is not excluded. Neither
such a reduction nor an accelerated canonical computation was obtained
in this attempt. Do not search for a more elaborate common reversor or
enlarge its finite verification range as the next research step.

The [implicit matrix-core theorem](../../algebraic-matrix-core-obstruction.md)
also closes the attempt to hide the shared A/P model in high-degree
algebraic features of small matrices. For a regular action of a complex
linear algebraic group contained in GL_d, a nonconstant equivariant map
on all Catalan states forces d>=c_n-1 once c_n>=74 and alternating
containment holds. Tensor, symmetric and exterior powers, projective
actions, arbitrary decoder complexity, and infinite-order generating
matrices do not evade this bound. The finite encoded image is controlled
by a finite component quotient, to which Borel--Serre and Collins apply.

This is not a reason to strengthen that contract further. A-only and
canonical-only transformations are outside the theorem, as are
nonalgebraic arithmetic rules and arbitrary succinct large matrices.
No shorter canonical return was obtained here. Do not make another
representation-class obstruction or a larger small-domain audit the
default continuation; the constructive target remains an actual return
identity with accounted endpoint, elapsed time, and terminal parity.

The subsequent [free-group test](../../free-word-period-obstruction.md) makes
one canonical-only check outside that algebraic-action contract. A
fixed automorphism acting on a finite orbit of word conjugacy classes
must have that orbit's period dividing its homology action modulo three.
The known width-50 period forces at least 109,955 free generators;
width 69 forces at least 470. Actual-word encodings lose one in these
bounds via a fixed-marker construction. The full-domain two-sweep model
also needs exponential rank, independently of canonical period growth.

The new ingredient is Handel--Mosher's periodic-conjugacy theorem, not
an assumption that abelianization distinguishes encoded words. This
handles infinite generated groups and compressed noncommutative words.
Seven tests and charged literal controls verify the arithmetic and scope.
It gives no canonical acceleration: the large-period inputs are supplied
and independently replayed. Close fixed word automorphisms here; do not
continue with tighter matrix-order bounds or a different fixed alphabet.
Parameterized return transformations remain outside these results.

The [endomorphism follow-up](../../word-endomorphism-periods.md) includes fixed
noninvertible substitutions on actual words. For a word of period p,
Fix(alpha^p) has rank at most the ambient free rank, and alpha restricts
to an order-p automorphism. Its action on that subgroup's integral
homology is faithful. Thus the earlier exact cyclotomic degree mu(p)
also bounds the alphabet rank, without a linear decoder. The width-50
and width-69 requirements are 219,910 and 3,538. The finite-action
extension uses a minimum-rank retract and a family fixed subgroup,
strengthening the shared full-domain bound to C_n-1 under the existing
alternating-containment and C_n>=74 hypotheses.

This does not treat conjugacy classes, nonperiodic latent words, or
state-dependent substitution programs. It reuses the old cyclotomic
envelope: rank d with d log(d+1)=o(n^2) would imply subexponential direct
simulation, but no such embedding is constructed. Six tests and a
hashed audit cover erasing substitutions and arithmetic, reusing the
already charged large periods. No interaction rule shortens the
width-42 computation. Close noninvertible fixed-word variants too;
neither another alphabet optimization nor a larger supplied-period
audit is a constructive continuation.

The [fixed-hierarchy result](../../hierarchical-clock-models.md) closes the
proposal to support A and P by nonlinear updates of a common small-branch
tree. Every prefix gives an invariant equivalence relation; primitivity
forces the first informative level to distinguish all C_n states under
one parent. Thus branching is at least C_n for every n>=2, even at
unbounded depth and with globally noninjective updates. This is a new
corollary of the existing primitivity theorem, not a new group theorem.

Keep its scope explicit. On one canonical cycle, branching need only
accommodate every prime divisor of p_n; no asymptotic prime-factor bound
is known. Supplied mixed-radix odometers attain that condition. At width
four, A alone has an exact five-branch hierarchy on all fourteen states,
whereas the shared bound is fourteen. A binary prefix-replacement
five-cycle changes depths and escapes the interface. Large-radix
arithmetic can also be succinct, so the branching bound is not a general
bit-complexity lower bound.

Six tests and exhaustive controls of all 16,384 binary depth-three
endomorphisms verify the implementation and scope; prior periods and
primitivity checks are reused with their hashes checked. Do not spend
another cycle optimizing fixed hierarchical codes or extending these
representation obstructions. A productive tree continuation must actually
reshape the representation or specialize to the canonical schedule and
construct a long return without reading its interior states. No such
constructor was obtained in this attempt.

The [split-return calculation](../../split-return-product.md) now tests a
nonlinear tree cancellation with its full clock. For K=A^-1 F, the first
prime factor determines a product of two independent ordinary sweeps.
Their periods combine by lcm, and the terminal observable is counted
exactly. The constructor turns 641,483 paid source sweeps into the exact
summary of a 21,181,827,520-step K cycle on R_35||R_50; the weighted
duration is 88,694,944,342. This is not a canonical width-85 count.

The canonical application does not close recursively. Splitting R_n
gives the original n-cell root predecessor and an empty second factor,
so its source cost is exactly p_n. Treating the remaining child as an
ordinary (n-1)-cell sweep would change the dynamics. Moreover F=A K
alternates K with a coupling operation A; already at R_3 these operators
do not commute. Retain the product-return identity as a tool, but do not
increase its split-input benchmark or call its lcm formula a canonical
counter. A useful next construction must account for the coupling
between such product excursions, or use a different recursive family.

The [coupling test](../../split-return-coupling.md) now resolves that immediate
follow-up. For every n>=2, F exchanges the disjoint head-one and
second-zero sections, and its canonical orbit stays in their union.
Its first prime factor changes at every step, whereas all powers of K
preserve it. Thus there are no uninterrupted K-product excursions in
that canonical schedule. The exact two-step coupling elimination is
conjugate to P^3 A E with clock head+4, precisely the old two-zero family.
The physical section shift has an explicit terminal-bit coboundary,
checked against full excursions as well as endpoint formulas.

Close direct transfer of the first-prime product shortcut here. Repeating
the existing arithmetic induction under this new name will reproduce the
same positive-power bottleneck. Any further coupled-block proposal must
supply an identity beyond that induction and show a real construction-cost
advantage; otherwise change construction. No general counting lower bound
or growth theorem for p_n follows from this failed transfer.

## Previous direction: exact canonical membership with efficient set counts

The primary constructive target is now a compact
[invariant score and approximate clock](../../invariant-score-counting.md).
When I=sum(sA-s)^2=0, s(R)=1, and the off-root clock residual J<1,
the second-moment sums overestimate the true counts by less than one.
Flooring them gives the exact period and terminal-one count. There is
no Booleanity requirement. For supplied rational linear feature
families, exact normal equations first determine the full affine space
of invariant normalized scores, then minimize J on it. The complete
solver is implemented and costs poly(n,S) in total feature encoding S.
Thus a uniformly feasible family with S=exp(o(n)) suffices, without a
small score-parameter bound or general real-feasibility solver. Such a
family is still unknown. Exact invariance is the additional requirement
compared with the fully approximate route below.

The [weighted-return score theorem](../../weighted-return-scores.md) now gives
a precise section-based version of both certificates. Optimize
sum_(y!=r) (H(Fy)-H(y)-t(y)s(y))^2/t(y), the exact contracted physical
clock loss. Invariant scores with root value one and loss below one
recover elapsed and terminal counts by flooring weighted second moments.
Nearly Boolean scores can instead use the robust certificate with the
proved physical foreign-cycle lower bound 467 on the sixteen-zero
section. Its clock budget is 4203/16; the total score-error budgets are
unchanged. Dyadic duration divisors lose less than a factor of two while
keeping controlled denominators for binary-encoded durations.

This supplies a new aggregation target, not a subexponential constructor.
The exact finite-table solver explicitly pays for every section state.
Coordinate-indicator score/clock spans succeed at physical widths 17--20
and are excluded for the exact-invariant certificate at 21 and 22.
The audit checks all 196 section states through residual width six and
91,764 physical excursion sweeps, with independent period/parity controls.
At width 48, retained block words 001, 010, 011 have foreign physical
periods 869024, 452502, 231724, all longer than the canonical 115198.
Following each surviving candidate's cycle is therefore not automatically
a cheap rejection strategy; these are finite controls, not growth bounds.

For learned or approximate features, prioritize compact weighted moments
and return correlations that can be certified globally. Sample accuracy
and independent-looking rejection rates do not bound these total losses.
The specific next construction problem is an ordered feature family
whose return correlations can be aggregated without listing C_(n-16),
and whose optimized losses meet one of the two certificates. The present
results do not supply that family or justify extrapolating a finite fit.

Uniform global feature discovery has a new
[invertibility obstruction](../../uniform-invertible-score-obstruction.md).
A fixed pair of invertible letter matrices with any fixed polynomial
readout, invariant on every Catalan state at all sufficiently large
widths, is constant on each width. The positive-height context proof
removes the older spectral/class-function hypothesis. It also covers
fixed combinations and polynomial combinations of such models, and
width coefficients generated by fixed invertible linear recurrences.
Arbitrary width-dependent coefficients in the quadratic solver remain
outside this theorem.

For finite-group features with a fixed real decoder, allowing positive
global invariance error does not help. A defect delta is copied onto
2^t distinct Catalan states at widths n_0+D t, forcing exponential total
loss. Even a subexponential loss bound therefore forces exact invariance
and the width-only conclusion. This applies to any fixed collection of
permutation-automaton features with any fixed decoder. The full-domain
assumption matters: erodible-only or canonical-only invariance is not
covered. The 21-state sector model escapes by using singular letter
matrices, with ranks 6 and 14. Thirty-five focused tests and complete
finite-group readout certificates accompany the proof.

The [fixed-width extension](../../fixed-width-reversible-obstruction.md) now
transfers those constraints to a single large width. Width-residue
forests and neutral root prefixes prove
osc(s_n)^2 <= (m-1) I_n / 2^t, where t grows linearly with n for a fixed
finite group. The readout may vary arbitrarily with n. An explicit bound
B<=2^(48m^3) also permits changing generators in a bounded group and
excludes some slowly growing finite-group models from both certificates.

There is a direct consequence for the user's false-positive cascade idea:
every sound Boolean filter from a bounded reversible finite-state model
retains exp(Omega(n)) false positives. No invariance or clock condition
is assumed on the filter itself. On foreign cycles its crossing loss
satisfies I<=2F; the oscillation bound then forces exponentially many
accepted foreign states unless every state is accepted, a case with an
independent exponential foreign-prefix family. This rules out a fixed
finite cascade followed by survivor enumeration, even if refitted at
each width. It does not rule out symbolic aggregation of its survivors.

Prioritize global automata that can merge or discard partial states,
products of local filters with controlled representation size, or growing
architectures whose combined finite group is not bounded. Merely changing
the decoder at each width is insufficient for fixed reversible features.
The new theorem supplies no positive canonical feature family. Its
certificates are computed without canonical orbits; 45 focused tests pass.

The [balanced-block construction](../../balanced-block-filter-obstruction.md)
substantially strengthens the enumeration obstruction. A q-state
reversible deterministic automaton accepting O_n retains at least
C_L^(floor(n/L)-q^2) foreign states whenever L>=4 and floor(n/L)>=q^2.
Thus q=o(sqrt(n)) still leaves 4^(n-o(n)) false positives. The automaton
and final decoder may vary with n. Exact canonical recognition by this
architecture requires q>sqrt(n)/2. No canonical-period growth assumption
or uniform invariance hypothesis enters.

The proof appends a bounded state-repair word after arbitrary balanced
blocks, keeping a shielded foreign prefix. A graph certificate extends
it to singular models when the guard can enter the closed component of
the all-one block trajectory. With a different guard and a restricted
alphabet, the existing sector filter itself retains at least
12^(floor(n/6)-1) foreign states at every even n>=6. Consequently no score
depending only on that sector bit, n, and a root marker can satisfy
either score-and-clock certificate at those widths, regardless of the
clock. This closes the unrestricted-clock escape for that score family.

Continue toward symbolic aggregation and correction of survivor sets,
or richer score features that distinguish these explicit collisions.
Singularity alone is insufficient; a learned automaton should first be
checked against the protected-prefix certificate. The test is sufficient,
not universal: twenty singular three-state transition pairs fail its
default graph condition and remain inconclusive for that configuration.
Fifty-three focused tests and reproducible literal families accompany
the theorem. The general singular/growing-model problem remains open.

The [root-composition extension](../../erodible-block-filter-obstruction.md)
now supplies exponentially many collisions even after erodibility and
both known root colors are imposed. At even widths a six-cell guard
(1,1,1,1,2,0) excludes both canonical sectors while remaining erodible.
Restricting free and repair blocks to root compositions preserves
c=chi=eta=0 and yields 2^(n-o(n)) foreign states for reversible automata
with q=o(sqrt(n)). Exact recognition on this promise requires
q>sqrt(n/6), and the same collisions exclude scores based on these
automaton states plus core/color/root flags, independently of the clock.

The sector filter does reject this family. The full erodible-sector
promise therefore remains the next restriction needing a distinct proof
or a constructive counting method. It is not already canonical: exact
finite checks retain 44 states at n=8 versus period 30, and 500 states
at n=12 versus period 34, unchanged by adding the known root colors at
those widths. These finite numbers do not prove an exponential gap.
Neither the shielded guards nor the bad-sector root guard can simply
be used under the full joint promise. Sixty-two focused tests pass.

The [joint-sector survivor theorem](../../joint-sector-filter-obstruction.md)
now resolves the enumeration part of that gap. The aligned-sector root
compositions are exactly concatenations of U_j=(1,2j-1,0^(2j-2)). They
give 2^(L/2-1) interchangeable width-L blocks, all erodible. After fixing
O_4 to preserve the root colors, phase-graph repairs yield at least
2^(n/2-o(n)) joint-promise survivors for reversible q=o(sqrt(n))-state
automata. A closed-component certificate covers some singular models
as well. Neither canonical-period growth nor false-positive labels are
needed to rule out enumeration of every survivor.

The stronger all-width foreign-state bound inside the joint promise is
still open. This distinction matters: the new theorem alone does not
exclude exact membership or score-and-clock certificates. Finite tests
of O_4 followed by sector root compositions already have two canonical
members at n=14, so a singleton assertion for that language is false.
There are 10,240 literal repaired candidates in the saved audit and 71
passing related tests. Further filter discovery should target models
whose accepted sets can be counted and corrected symbolically; merely
reducing an exponential candidate list is insufficient for this route.

The [canonical-anchor criterion](../../canonical-anchor-filter-obstruction.md)
now supplies a polynomial compiler for that root-block language. It counts
all transitions of an exponential alphabet by unique-composition dynamic
programming and reconstructs repair witnesses without listing the blocks.
The target may be the automaton output of either O_n or the explicit
canonical predecessor (1,n-1,0^(n-2)); any closed padding loop is allowed.
This resolves all 54 previously inconclusive three-state models. Complete
finite certificates and a proved 48-width lift show that **all** filters
with at most three states accepting both anchors retain
8^(floor((n-4)/8)-2) joint-promise survivors for every even n>=20.

This is a further enumeration obstruction, not an isolation theorem for
canonical membership. For larger models the criterion remains sufficient,
not universal. Use its polynomial compilation to test proposed global
features against known canonical anchors without paying for their periods.
The constructive gap is still an exactly countable representation that
separates the canonical contribution. Merely computing the explicit
root-composition subfamily's output histogram does not close that gap.
Seventy-nine related tests pass, with 17,904 verified finite certificates.

The [root-family transfer](../../root-family-transfer.md) gives an exact
polynomial-size aggregation for arbitrary fixed DFA filters: q+q^3
unary transfer states count all O_4-prefixed aligned-sector root
compositions and their terminal-one subset. Strongly connected components
give a complete decision of finite, polynomial, or exponential growth
for this whole family. An exponential result supplies distinct physical
witnesses on an arithmetic progression. The proof holds for every q;
5,898 small models and 76,674 independent width controls audit the code.

Do not attempt to generalize the two-anchor implication to every finite
automaton by larger alphabet searches alone. The regular language
(10)* union 10 1* 0* accepts exactly O_n and A^(-1)R_n on each Catalan
domain n>=3. Its ten-state product DFA keeps only O_n from the entire
O_4-prefixed family, at every width. Thus the two-anchor premise permits
a constant survivor count once false negatives are allowed. Additional
dynamics or a soundness certificate is essential.

The new rational counter is not a canonical counter: this root family
is not invariant, and isolating its canonical intersection would still
require weighted return information. Continue toward full-domain score
and clock certification or a proved weighted section construction.
The transfer is useful for exact aggregate diagnostics and for rejecting
enumeration strategies whose fixed filters have productive branching.
Eighty-seven related tests pass; no subexponential pulse algorithm follows.

The [uniform DFA invariant compiler](../../uniform-dfa-invariants.md) provides
an exact replacement for anchor-only soundness checks when the transition
tables and decoder are fixed across widths. A nonempty-Dyck grammar
computes the components on which every invariant readout must be
constant. Positive-width dependency cycles distinguish defects at
arbitrarily large widths from finite exceptions, whose exact last widths
are computed by a DAG recurrence. Root-word summaries then force the
components needed for canonical acceptance. This handles singular
transitions and explicit width residues without orbit enumeration.

Use this as a certification stage for proposed global automata. It
exports both the smallest normalized Boolean filter and the complete
affine scalar family; the latter feeds the existing exact clock solver.
For cascades, use a joint product automaton and charge its size, rather
than multiply sampled rejection rates. Exponential root-family growth of
the minimum excludes survivor enumeration for every invariant normalized
decoder of those tables, but still permits symbolic aggregation.

All 746 architectures with at most three states, under both unrestricted
and even widths, compile successfully and have exponential minimum
root-family growth. This is a compiler audit, not a strengthening of the
previous three-state bound. The known sector architecture supplies a
nonconstant invariant control; exact-root exceptions at widths 2,4,8,20
give cutoffs 3,5,9,21. Exported sector scores with unary clocks certify
width four and fail at width six. Ninety-seven related tests pass. Search
next for richer singular transition structures with useful invariant
components and a feasible score/clock pair. This still does not cover
arbitrary rules sound only on the canonical cycle or extra promised
domains; whole-domain invariance is a sufficient, stronger contract.

The next counter experiment produced two all-width obstructions. The
[integer certificate](../../sector-counter-obstruction.md) proves that every
additive invariant transition statistic of the known sector DFA is
constant on S_0 union S_1 at each even n>=8. The counter group and all
weights may vary with n. Seventy-one physical source rows generate ten
integer directions; two complete Dyck grammars show that these directions
contain all within-sector deviations. Padding brings the physical source
constraints to the requested width, so no common coefficients across
widths are assumed. A separate root marker does not repair the additive
score for any clock at even n>=10.

The stronger [counter-collision construction](../../sector-counter-collisions.md)
does not require the counters themselves to be conserved. Put P=(1,3),
Q=(0,0). The canonical state A^2 O_n=(PQ)^m||(1,1)^r, n=4m+2r, has
the same complete sector-DFA edge histogram as every Dyck reordering
of the P and Q blocks. The C_m-C_(m-1) reorderings starting PP have
chi=1 and are foreign. Thus arbitrary nonlinear decoders of those
counters retain exponentially many false positives, and neither the
exact nor approximate score/clock certificate can pass. The proof
extends to any base automaton satisfying the same two-loop condition,
including products, without a bound on counter size or decoder power.

The limitation matters: adding the known chi filter removes this witness
family. This is not yet a counter-feature obstruction on the full
erodible, root-color, sector promise. For the finite-state route, target
order-sensitive state refinements or feedback, and test them on that
promise. Merely adding weighted or modular transition totals to the
sector automaton cannot solve the membership problem. The audit checks
2,858 explicit collisions and symbolic counts at widths 10^6 and 10^50;
115 related tests pass. Symbolic counting and correction remain open.

The [joint-promise construction](../../joint-counter-collisions.md) closes this
gap for survivor enumeration. Eleven sweeps of two width-sixteen root
compositions produce distinct blocks with equal sector-DFA transition
histograms and aligned-pair histograms, including pair-position parity.
Their boundaries stay inactive throughout the eleven sweeps, certifying
erodibility of every substitution word. The all-zero word is A^14 O_n;
all 2^floor(n/16) choices share c=chi=eta=0, S_0, the terminal bit, and
the root flag. Fixed prefix/suffix windows totaling o(n) still leave an
exponential family. Randomized filters restricted to these data retain
at least (1-delta) times the family size in expectation when canonical
acceptance is at least 1-delta; no independence assumption is used.

This construction alone does not give an all-width foreign count or
score/clock exclusion on the joint promise; the subsequent section-prefix
argument below supplies those for its first-bit-one half. At width 32,
the nonzero word 01 is
canonical, whereas 10 and 11 are foreign. Determining the canonical
intersection of the family is a concrete target for symbolic correction.
For learned features, retain order beyond the present summaries: adding
cell position modulo 2 or 4 to the sector DFA still preserves the
collision, while modulo 8 distinguishes the supplied blocks. That last
fact alone gives neither soundness nor an effective membership test.
Another precise target is the graph joining sweep edges and equal-feature
classes on the promise. It is connected at widths 4,6,8,10,12, forcing
every invariant readout of these features to be constant there; an
all-width connectivity theorem remains unproved. The saved audit checks
1,008 constructed members and 35 window controls, with 126 related tests.

The [section-prefix recognizer](../../section-prefix-recognizer.md) resolves
the next distinction exactly. The known I_16 suspension and its distance
to the next section visit depend only on seventeen occupancies. A fixed
table recognizes membership and gives the clock with no physical sweeps;
an equivalent 1,143-state binary DFA makes the invariant available to
the countable-feature pipeline. Reading only sixteen cells cannot decide
this predicate. Its prefix description also proves balanced right-extension
closure and yields the exact terminal-one count by append-one bijection.

On the binary collision family, I_16 is exactly the condition that the
first bit is zero. The rejected half gives the missing all-width foreign
collision and score/clock exclusion for the original core/color/sector
histogram interface at even n>=18. With I_16 and every smaller known
section filter imposed, the remaining 2^(floor(n/16)-1) members still
have identical old features and clock 437. Their full transition counts
also agree in the product of the sector DFA with the new prefix DFA.
Thus this larger counter model still cannot make survivor enumeration
subexponential. Whether a remaining word is canonical still depends on
more than its first bit: 01 is canonical at width 32. The next constructive
target is its induced tail dynamics or a countable ordered feature that
separates the retained family. Merely adding I_16 counters to the existing
model does not supply that distinction. The proof and audit cover 91,764
section-tower states, 1,006 block words, and 145 related tests.

The [local-score theorem](../../local-score-obstruction.md) excludes a broad
candidate class for both routes. On an erodible Boolean cube of dimension
r=n/2-2, the canonical indicator is a singleton. Arbitrary sums of
functions of k augmented cells become degree-k polynomials. For the
invariant normalized score, this forces
J>=2^r/(sum_(j<=k) binom(r,j))-1. In particular k=o(n) gives an
exponential clock-loss floor, irrespective of the clock architecture
or number of score features. Both known prefix colors are zero on the
cube, so adding them or erodibility does not repair this score class.
The separate Booleanity-based lower bound covers the fully approximate
certificate. Do not transfer these bounds to arbitrary global features.

The next search should use global countable features, including compact
automata for products of local tests. A 21-state sector automaton already
bypasses the cube obstruction. Together with a constant offset and unary
clock features, joint synthesis at width four gives a non-Boolean score
with J=386/425, squared readout 158/25, and exact period six by flooring.
No orbit labels enter this construction. Its raw and cubic rounded sums
are wrong. Width six excludes the corresponding zero-offset sector/unary
family, so this is a synthesis control, not a uniform construction.
Sixty focused tests pass. Use learning to propose global feature
structures; coefficient fitting in a supplied linear span is exact.

A complementary target is the
[robust score-and-clock certificate](../../robust-root-isolation.md). For

    B=sum s^2(s-1)^2,       I=sum (sA-s)^2,
    J=sum_(x!=R) (hA-h-s)^2,

the fixed bounds B<=9/256, I<1/2, s(R)>1/2, J<9/8 certify exact
canonical threshold membership. The cubic 3s^2-2s^3 has total counting
error at most 7/32, including on the terminal-one section. These are
global sums, not empirical losses. Four moments and sweep correlations
evaluate them in polynomial time in the supplied automata encodings.
No orbit labels are needed by the compiler.

The new synthesis target separates the score complexity from the clock
complexity. For rational linear feature families with q score and m
clock coefficients, eliminate all m clock coefficients by exact normal
equations. The minimum clock loss is quadratic in the score coefficients.
Only four degree-at-most-four inequalities remain. Theoretical synthesis
and count extraction cost 2^O(q) poly(n,S), where S is the total feature
encoding. Thus q=o(n), S=exp(o(n)), and a uniform feasible-family
construction suffice; m does not enter the exponent. General nonlinear
real feasibility is still unimplemented, but symbolic elimination and
independent rational verification are implemented.

Next work should target uniformly constructed score features, then fit
the clock exactly rather than learn both models numerically. Search for
ordered or nonlocal features beyond the known colors, without building
them from a paid canonical lap. Keep the total feature-construction cost
and the number q of score coefficients explicit. Numerical learning can
propose coefficients; the full-domain rational checks must certify them.
Forty-three focused tests pass. The width-four known-color family
s=1-theta*chi with complete unary clocks is excluded without orbit
labels: its minimum J over both parameter blocks is 95/17>9/8.

The older augmented-pair obstruction does not transfer automatically:
for an exact canonical score it gives J>=4/5601, below the new tolerance.
A later [six-relation calculation](../../clock-window.md) gives squared
error over 195 on the canonical window, closing this gap.
[The height argument](../../clock-locality.md) also excludes every
sublinear order at even widths on the full domain. The paid
width-four canonical-score control does show that positive clock error
can suffice: unary clocks have minimum J=10/17, which certifies counts
although no exact unary clock exists. Its root flux rounds to the wrong
period, so use the cubic score readout, not the fitted root flux.

The preceding constructive target was a compact
[potential with a certified membership gap](../../amplified-potential-counting.md).
For loss E<=c/C_n with fixed c<1, a degree-O(n) polynomial sharpens
the normalized score. The implemented symmetric-power transfer sums it
using binom(5d+2+K,K) multiplicity states, so a supplied d=o(n) potential
with subexponential encoding size admits subexponential exact counting.
This weakens the earlier required loss from order C_n^-3 to order C_n^-1,
at the cost of a stronger model-dimension requirement. Construction of
the model must still be uniform and charged.

The [single-potential construction](../../potential-only-counting.md) supplies
the exact starting point. For a static h,
put P=1+h(R)-h(AR) and g=hA-h+P*1_[root]. The sole equation
sum(gA-g)^2=0 forces g to be the exact canonical indicator and P to be
the period. Second moments and a fixed two-sweep correlation compile the
loss and terminal count in O(n^2 d^4) arithmetic operations for a
d-state weighted automaton. There is no separate Booleanity constraint.

For supplied rational linear features, the loss is a positive
semidefinite quadratic. The implemented solver obtains its exact global
minimum by rational normal equations and independently verifies the
result, without positive orbit labels. A positive minimum excludes exact
potentials in the span, but need not prevent exact counting. With N=C_n,
the new bounds certify threshold membership when E<1/N and both rounded
integer counts when E<3/(N(N^2-1)). A readout-dependent test can succeed
at a larger loss too. Exact rational wrappers implement both certificates.
When raw rounding fails, polynomial amplification can now exploit a
fixed membership margin if its symmetric-power dimension is affordable.

A uniformly constructed exp(o(n))-size rational feature family meeting
the stronger direct-rounding loss budget would give the required bound.
For the weaker fixed-gap budget, additionally control the dimension in
the symmetric-power bound. General nonlinear existential-real synthesis
retains exp(O(d^2 log(n+d))) cost with the weaker loss target: compile
the amplified polynomial sums and use half-integer feasibility cuts.
No uniformly cheap family meeting either target has been found.

Unary occupancy families work at widths 1--3 and have strictly positive
minimum loss at widths four and five. Pair families work at widths 3--5,
but the strengthened augmented-pair obstruction gives the quantitative
floor E>=8/(8n+18950359) at widths 16q,16q+1,16q+2. This excludes even
the weaker membership loss target at those widths. It is a bound for
this potential-certificate interface, not every possible threshold
classifier. The finite fits are synthesis controls, not a reason to
enlarge pair tables. Seek richer ordered features or a compact nonlinear
matrix architecture, with construction and coefficient costs charged.
These exclusions concern the one-potential routes just described.
General nonlinear real feasibility remains theoretical; a small
floating-point loss is not a certificate.

The preceding constructive route is [algebraic membership synthesis](../../algebraic-membership-synthesis.md).
For a d-state real weighted automaton f, compile the exact Catalan sums
B=sum f^2(f-1)^2, I=sum(f-fA)^2, and R=f(root)-1, together with
cardinality S and terminal count V. Tensor moments and the four-state
sweep transducer evaluate these without orbit enumeration. Minimizing S
by existential-real feasibility finds the true period if the model class
contains the canonical indicator. The automatic cost is
exp(O(d^2 log(n+d))) poly(n), including polynomial expansion, so the
existence bound d=o(sqrt(n/log n)) alone would suffice; no separate
learned constructor is needed under that hypothesis.

For independently certified root isolation, add a second automaton h
and the exact squared-error equation for
h(Ax)-h(x)=f(x)-S*1_[root]. Cycle sums exclude every extra accepted
cycle. Booleanity follows from invariance, root acceptance, and the clock
equation; the earlier claim that all four were necessary was too strong.
The clock equation alone is insufficient: root-only f with h=0 passes
it but fails invariance. With indicator/potential
dimensions bounded by D, feasibility and count extraction cost
exp(O(D^2 log(n+D))) poly(n). Searching increasing D eventually gives
an exact algorithm, but the required dimension growth is unknown.
Shared-parameter architectures of polynomial dimension offer the broader
sufficient target q=o(n/log n) parameters with polynomial entry degree
and coefficient size. Their construction must be uniform and charged.

The compiler and exact rational verifier are implemented. Full symbolic
two-state constraints, signed models, terminal emissions, and complete
root-isolation countercontrols pass fourteen focused tests. The known
color family is solved exactly at width 100 without a lap; it still
accepts many foreign cycles. Canonical trie/phase controls pay for their
full laps. No general real-feasibility solver is implemented, and neither
the indicator nor potential dimension bound is established. Next model
discovery can use these exact full-domain losses without positive orbit
labels, but a small floating-point loss is not a certificate. Prioritize
a provably compact static architecture or a representation lower bound
for a well-specified architecture, rather than enlarging a paid trie or
confusing its static states with an autonomous A/EP quotient.

The [infinite-family triple result](../../sparse-triple-obstruction.md) excludes
exact canonical representations formed only from sound static triple tests
of z_i=(x_i,prefix_mass_i). At every width 16q an explicit foreign state
matches some canonical state at every triple of positions, including
distant triples. Arbitrary nonlinear tables, complete triple coverage, and
random chaining do not help. The witness also passes chi=eta=0, but is
nonerodible and misses I_16 above width sixteen. Keep that limitation
explicit; the theorem is not an obstruction on the combined promise.
The finite certificate uses a different quiet cycle and the longer
435-step initial history; all 816 residue triples have explicit matches.

The [combined-filter power theorem](../../filtered-power-rank.md) now closes
a different promise gap: universal exact spatial sweep-power tables
still require exponential aligned-binary rank after imposing erodibility,
both root colors, and I_16 on input and output. The reverse-erasure seed
already lies in the section; ancestry and balanced-prefix coupling put
every completed witness there. Any fixed finite collection of these
section tests can be imposed with a constant overhead. This does not
extend the static-triple false-positive result above or obstruct scalar
counting. Do not use the combined promise alone as justification for a
small exact power table. The constructive filter target remains a sound
outer approximation with efficient counts or branching; the costs of
constructing the filters and counting their intersection both matter.

The [relaxed-filter trade-off](../../relaxed-power-filter-tradeoff.md) now
quantifies the false-positive escape for those power relations. A real
linear interface of dimension D must retain at least 2^r/D witness
outputs per input on average. Over any field the corresponding bound
is D(2B-1)>=2^r. Both extend to randomized filters in expectation, with
the compiler shared across input queries. Balanced hash controls attain
the real bound, so small sound filters are possible but leave large
lists. Materializing the interface and listing every surviving endpoint
has exponential worst-case work even after the combined promise. This
does not charge an early-stopping verifier for unexamined candidates or
rule out symbolic counts of a large accepted set. Keep those distinctions
when evaluating a learned filter: rejection coverage, final representation
size, and aggregation are separate obligations. The next constructive
target remains canonical cardinality or symbolic aggregation, not another
universal linear endpoint table with an enumerate-all fallback.

The [erodible fixed-period transfer](../../erodible-short-cycles.md) now enforces
the erasure promise without simulating erasure. A nonempty return to its
initial temporal frontier at height zero is exactly a surviving shielded
prefix. Excluding these returns gives exact fixed-period counts and core
size counts, polynomial in width for a supplied fixed period. Completed
reverse closures certify the entire all-width counting polynomials for
periods one through fourteen: none supports an unbounded-width erodible
family. This is a screening tool for a repeated-cycle obstruction, not
an all-period impossibility theorem or a canonical counter. A successful
directed cycle in such a completed spatial graph would instead produce
an infinite erodible family; canonical feature compatibility and I_16
membership would still need proofs. Do not assume H(x)<=period(x): even
every phase of one erodible five-cycle violates that inequality.

The [contact characterization](../../periodic-contact-transfer.md) now removes
the unbounded-height issue for every supplied period t. A cycle is
erodible exactly when every prefix surplus attains zero somewhere on
that cycle. At a periodic cut this fixes its height from its flux word.
The resulting erodible spatial language is regular, with a rational width
series and an exp(O(t log(t+1))) finite transfer construction. A successful
directed cycle gives an explicit infinite erodible family; an acyclic
successful graph gives a finite maximum width. Time-rotation multiplicities
and integrated temporal constraints substantially reduce the audited
graphs, but do not give a polynomial-size theorem.

The new audit completes periods 1--20,23,24, all with finite width
support; periods 21 and 22 are capped, not excluded. Increasing that
small-period cutoff alone is not the next target. Every I_16 section
return has duration x_0+466>=467, so a family in that suspension needs
a physical period at least 467. Prescribing the first seventeen temporal
columns of the canonical width-eighteen orbit gives a complete two-state
boundary graph at period 468, with only width eighteen possible.

The [explicit-profile lower bound](../../contact-profile-obstruction.md) now
excludes using the full forward contact graph as the canonical counter.
At every period t its first row retains at least (L_t-1)/t time-rotation
classes, where L_t is the Lucas number. Since p_n>=n, constructing that
graph at the canonical period already costs exp(Omega(n)). This model
stores all locally admissible profiles; the bound does not apply to
symbolic sets or spatial coaccessibility proved before expansion.

The same work finishes the previously capped period-470 prefix search.
After its eighteenth prescribed cell there are exactly 2^73-1 local
continuation profiles. A uniform three-phase terminal-forcing rule proves
every mixed low/high choice spatially dead. The entire independent-choice
family has one accepting two-cell suffix, at every number of motifs and
every allowed delay. Symbolic pruning therefore completes the seventeen-
cell prescribed prefix with four graph states and unique total width
twenty. Repeating the eighteen-cell prefix history cannot yield wider
erodible completions either. The reference history still costs a full lap.

The [fixed spatial lookahead obstruction](../../fixed-lookahead-obstruction.md)
now applies to every fixed depth k, even when all retained columns are
checked jointly over the whole time circle. Concatenating projected
canonical loops gives exp(Omega_k(p_n)) profiles at t=p_n after finite-bank
padding. This unrooted family has bounded head values. The stronger
rooted construction uses t=2p_n: it appends such blocks to one actual
canonical lap and has exactly one root visit, so its head and flux words
are primitive. There are exp(Omega_k(n)) distinct rooted false positives,
even after rotation identification. At width fifty, depth sixteen leaves
2^236 candidates at period 879644. Direct witness checks and 29 focused
tests pass. The theorem excludes explicit profile enumeration after
bounded lookahead, not all rooted algorithms or scalar period counting;
it does not prove that a counter must query t=2p_n. The finite bank is
effective for its own gcd, while the all-n proof only needs existence
of a finite bank attaining the eventual gcd.

The [symbolic suffix counter](../../symbolic-suffix-counting.md) now supplies a
general constructive escape for **supplied** boundary families. With w
remaining physical cells, suffix configurations number C_(w+1). Boundary
letters are deterministic partial injections. A concatenation/addition
circuit is evaluated as matrices, with contact inclusion-exclusion and
signed terminal weights supplying both parity counts. The modular cost
is exp(O(w)) poly(g,log T,log M), including the letter-encoding size. A
common initial prefix, its prescribed height, and an unambiguous family
of exact boundary words bound final counts by C_(w+1), so O(w)-bit modular
arithmetic recovers exact counts even when intermediates would be huge.
Generic results are labelled as residues until a bound is justified.

The engine rejects the actual prefix family W(U+V)^r at cut seventeen:
U is the width-eighteen loop repeated twice, V the width-nineteen loop,
and W the width-twenty loop. At r=10^100 it counts zero suffix completions
using fourteen states, 559 circuit nodes and 19944 scalar products. The
1874 reference sweeps and boundary-letter scans are charged. This supplied
period is 470+936r, not the previous theorem's 2p_n. Twenty fixed-prefix
cases agree with the earlier complete spatial graphs; independent full
trajectories and the integer-growth control are also checked. All 37
focused tests pass. The counter uses no motif-specific acceptance rule.

The [stopped-prefix construction theorem](../../root-return-circuits.md) now
closes the remaining period-readout gap. For k=n-w prefix cells, the
prefix (n,0^(k-1)) identifies the full root by total mass. Stop on its
first positive return and pad to H=C_n. A clock/parity matrix algebra
on C_(w+1) suffix states has one compatible word and reads (1,p_n,
(-1)^epsilon_n). Evaluation modulo 2H+1 recovers the exact clock with
O(n)-bit integers. Root anchoring removes the need for contact
inclusion-exclusion. A sound, unambiguous circuit covering the canonical
stopped path, constructed in exp(o(n)) work with w=o(n), would therefore
give the complete requested pulse count in one contraction.

The automatic baseline builds a controlled prefix graph and compiles
its padded first-return language by noncommutative matrix powering.
Its inputs are n and the split, with no supplied period. The audit has
21 complete profiles and eleven circuit-budget outcomes. At width twenty,
the horizon is 6564120420 and the recovered result is p=470, epsilon=1,
pulses=921. The 84-node final circuit costs 471 enumerated prefix states
and 16854 allocated nodes to obtain; this is not a fast constructor.
With one suffix cell, prefix enumeration has exactly p_n+1 states.
Six new tests bring the focused total to 43, all passing.

Any single uniform prefix automaton of S states yields a one-step
root-return transfer of dimension at most S C_(w+1). The existing rank
theorem forces S C_(w+1)>=p_n+1. Thus S=exp(o(n)) and w=o(n) would imply
that direct simulation is already subexponential. Do not raise the
baseline's circuit cap or seek a small uniform state table as the main
repair. The surviving target is a circuit constructed for the single
horizon C_n, or a richer arithmetic construction, without flattening it
into a small one-step automaton.

The [support-annotated circuit theorem](../../annotated-circuit-obstruction.md)
now limits that single-horizon escape too. If the real terminals carry
the k-cell prefix's exact zero/nonzero mask, a Boolean suffix-state product
extracts the full canonical support word with at most g_cat C_(w+1)^2
concatenations. The existing support-history separation then gives
p_n<=(2n-5)(g_cat C_(w+1)^2+1). This allows arbitrary sharing, depth, and
positive choice families, including ambiguous derivations; it does not
require a uniform transfer. Hence subexponential annotated size and w=o(n)
would already make literal simulation subexponential. Exact per-terminal
prefix-entry context enumeration has the simpler bound E C_(w+1)>=p_n.
Do not treat adding explicit masks or memoized exact entry states as a
free certificate for a compact boundary circuit.

The extraction implementation matches full reference mask laps in eight
cases. At width twenty the constructed circuit grows from 84 bare nodes
to 845 annotated nodes, and the extracted lap has 470 frames. These are
constructed sizes, not optimal-grammar lower bounds; the theorem is the
all-n argument. Five new tests bring the focused total to 48, all passing.
The stopped-return audit was refreshed after adding annotation support.

Separate coordinate grammars remain outside the theorem. An explicit
root-concatenation sequence at width 2r has O(r^2) shared coordinate rules
but needs at least 2^r-1 joint-mask concatenations. At r=64 the input has
2210 rules. The states are Catalan and erodible, but the sequence is not
an ordinary sweep trajectory. This is a format separation, not a fast
Snaperz constructor. A useful coordinate route must prove efficient local
gate compatibility and construction, rather than assuming cheap merging.

The [compressed coordinate certificate theorem](../../coordinate-lap-certificates.md)
now proves probabilistic local compatibility without merging the streams.
For every gate, three branch bits and nine nonnegative slack words encode
its exact rule by linear identities. Polynomial fingerprints over an
exactly constructed finite field check those identities in expected
poly(g,n,lambda) time for total supplied grammar size g. A candidate must
be fixed before the random point is sampled. False acceptance is at most
2^(-lambda); correct certificates have no false rejection. Initial root,
unique head-n occurrence, terminal-visit count, and alphabet/length bounds
are checked exactly. A detected violation can be localized to an exact
time and nonzero integer residual, without expansion.

The audit verifies fourteen known canonical laps and rejects a width-sixteen
false lap of length 35,357,590 whose only wrong transitions are its two
joins between true cycles. The input has 20,940 grammar nodes and uses 598
explicit source sweeps. Fixed evaluation at z=1 misses it by cancellation.
An explicit family at widths divisible by four uses just the known root
expansion prefix and a foreign three-cycle: O(n^2) grammar nodes describe
Theta(C_n) frames with two bad transitions. Construction and verification
are polynomial, whereas uniform transition sampling needs Omega(C_n)
samples for constant rejection probability. This family is nonerodible
and may fail aggregate tests; it is not a universal filter obstruction.
Eight new tests bring the related total to 56. This establishes a useful
global probabilistic filter, not a fast constructor or zero-error counter.
The next coordinate target is to generate the full certificate directly
from n in exp(o(n)) work: the branch/slack grammars are part of the charged
output, and no efficient pointwise-combination closure is assumed. Learned
or arithmetic proposals can use the verifier and its exact rejection
witnesses; raising reference-simulation limits cannot establish this bound.

The [one-gate flow grammar theorem](../../flow-grammar-obstruction.md) now
excludes a generic repair by compiling auxiliary SLPs from short
coordinate and pre-gate SLPs. With a=2^r and b=a+1, two periodic pulse
words give Catalan rows at width n=2r+4. All input, swept-output, and
pre-gate coordinate grammars have polynomial total size, but the flow at
gate one has at least 2^r concatenation nodes. Distinct length-b factors
give the unconditional lower bound. It also applies to pointwise addition
of two binary words and, after charging exponent bits, run-length grammars.
Prepending the known root expansion gives a unique head-n visit and a
duration below C_n without removing the lower bound. These rows fail
temporal consistency; the result does not exclude a compiler restricted
to actual canonical trajectories or early rejection before materialization.

The [modular pulse engine](../../modular-pulse-filters.md) gives an exact escape
for supplied arithmetic expressions. It counts truth patterns of k
single-residue congruences in 2^k polynomial work via generalized CRT and
subset inversion, including noncoprime moduli. It can locate rare violations
by exact interval counts. The flow obstruction uses only two pulses, so
its sweep formula is verified at every time without its exponential flow
grammar. Four shifted pulses also reject its temporal consistency. The
audits reach r=128; seven new tests bring the related suite to 63 passing.

The complete modular decision-program layer is now implemented. It takes
x_i(t) and pre-gate u_i(t), checks each gate with its own pulse set, handles
interval branches and the cyclic closing step, and verifies the unique
head-n visit and terminal ones. Accepted counts are exact. Its cost is
2^k poly(g,n), where k is the maximum local pulse dependency, not the union
of all pulses. Fourteen canonical interval certificates and three small
pulse-only certificates pass. The 70-test related suite includes stream
corruption, repeated laps, closure, shifts, and budget handling. Every
canonical source constructor in this audit still enumerates a full lap.

The [interval-clock obstruction](../../interval-clock-obstruction.md) gives the
necessary bound p_n<=(q+1)L for q distinct time cuts and common modular
period L. On any cut-free interval, identical clock residues give identical
full states; its length cannot exceed its active common period. This yields
an exact polynomial-time repeated-state filter, implemented before the
gate checks. At width 64 the 906-node false certificate of Catalan-sized
length repeats its state at times 64 and 67. With that preliminary filter
disabled, the gate checker independently rejects the transition at time 63.

For q=exp(o(n)) and log L=o(n), the representation bound makes literal
simulation subexponential already. In particular, moduli bounded by
M=o(n) have log L=O(M), while interval-only programs need p_n-1 cuts.
Do not pursue either small common clocks or purely interval-based fitting
as a new asymptotic escape. This is separate from the earlier
[single-floor theorem](../../modular-clock-obstruction.md), which excludes one
floor per coordinate per chart even with large moduli.

The [sparse-pulse mass theorem](../../sparse-pulse-mass-obstruction.md) now
closes the large-clock escape within the full single-residue interface.
For q time cuts and at most k pulses per coordinate on each interval,
log p_n <= log(q+1)+O(log n+sqrt(n k log(2+n/k))). The proof replaces
large-modulus predicates by their default false values. Small clocks have
period exp(O(B)); the large clocks affect few coordinate/time pairs. Total
mass bounds the number of rows near each periodic reference vector by
sum_(j<=d) binomial(n,j) binomial(n+j,j). Optimizing B gives the theorem.
No independence assumptions, decoder-size bounds, or exponential-period
growth assumption are used.

For g=exp(o(n)) and the checker's k=o(n), q is subexponential and the
theorem gives p_n=exp(o(n)) already. Merely increasing the clock moduli
cannot repair this route as an asymptotic speedup over a long lap. Along
any lengths with log p_n=Omega(n), a subexponential-cut description needs
k=Omega(n). This concerns the current full truth-pattern enumeration
regime; it does not prove all verification algorithms must pay 2^k.

The exact mass-capacity filter rejects huge-clock examples passed by the
previous lcm-only filter. It preserves injective Catalan clock-product
state words and the small actual canonical controls. Five new tests bring
the related total to 75. These are representation and filter audits, not
new canonical period values. The dense binary-clock example has 2^(n/2)
distinct Catalan rows with one modular interval predicate per coordinate,
so the sparse-pulse theorem must not be extended to dense tests at unit
cost. Those rows are not asserted to follow the Snaperz dynamics.

There are now two honest directions for this branch. An existence proof
for canonical sparse-pulse descriptions with q=exp(o(n)), k=o(n) would
prove the desired period bound and make literal simulation subexponential;
efficient synthesis of those descriptions would not be needed. Alternatively,
move to a genuinely richer representation: dense clock predicates, larger
pulse sets with a justified structured verifier, weighted return programs,
or scalar aggregate formulas. A section-state bound does not bound the
sum of return gaps. Require an actual canonical construction or a new
scope-correct theorem; more generic checker infrastructure or larger
reference-orbit fits are not the missing result.

The [dense-clock history bound](../../dense-clock-obstruction.md) now narrows
the first of those representation escapes. A chart whose full support
mask is any function of interval tests on r shared rotation clocks has
at most H-1+product_j max(1,2He_j) distinct canonical states, where
H=2n-4 for n>=3 and e_j counts the circle boundaries on clock j. This
works on one lap, with arbitrary real speeds and free nonlinear decoding
of the test bits. Pulling boundaries back through H steps bounds the
possible short histories; support separation makes their canonical
starting states distinct. The same method, with an affine hyperplane
arrangement bound, handles coordinate formulas using affine terms and
floors with r shared slopes and polynomially many offsets.

With polynomially many boundaries or offsets, r=o(n/log n), and a
subexponential number of charts, either representation forces p_n to be
subexponential already. An existence theorem in that regime would solve
the counting objective by literal simulation, but no such theorem is
proved. Enlarging clock periods or allowing irrational speeds does not
provide an escape. The single-lap binary-time diagram experiments were
already performed and remain approximately orbit-sized at tested widths;
this new theorem is not a lower bound on those diagrams. Native bit
extraction, unrestricted arithmetic decoding, and many clock directions
can hide too many boundaries for this argument. The binary counter control
uses either n/2 clocks or exponentially many one-clock boundaries.

Six focused tests and a paid 726-sweep canonical control audit accompany
the proof; 30 related tests pass. Subsequent work must supply a canonical
existence/construction theorem or a scalar aggregation mechanism beyond
these clock charts. Another generic checker or repetition of the existing
bit-order benchmark would leave the same missing step.

Temporal coaccessibility is implemented with polynomial delay, but the
exact local-degree count proves that temporal pruning alone leaves an
astronomical row. Do not raise that frontier cap or treat a larger fixed
lookahead as a general repair. Evaluating a supplied compressed family
against a small suffix is now implemented and proved. The missing step
is constructing small stopped boundary circuits with a validity proof
that does not expand their joint support masks or enumerate exact entry
states. Parameterized arithmetic proofs need a construction bound;
separately compressed coordinates now have a probabilistic compatibility
check but still need a construction bound for all auxiliary streams. Require
w=o(n) and subexponential total work; the one-contraction theorem supplies
the complete readout. Compression after a full reference lap does not
meet this target. Alternatively, use
constraints with growing spatial scope and prove a bound on construction
and counts.
Neither an all-period acyclicity proof nor a successful pumpable erodible
suspension family is established. The fixed-period machinery remains a
structural test, not a method to obtain the unknown canonical history.

The constructive priority is now the [sparse-scope graph theorem](../../sparse-scope-filters.md).
Scopes may use raw cells or occupancy/prefix-mass pairs. Given tree bags
covering all scopes and the physical path, their root-seeded least
invariant domain and both counts cost poly(n,M,L) exp(O(k log(1+n/k))).
The inverse sweep expands bags by only one neighbor on each side;
prefix masses change by local flux. Thus k=o(n) suffices under canonical
representability and a controlled scope/decomposition construction.
The constructor does not discover that structural family for free.

The local-window witnesses do not prove large graph width. At n=69,
four raw coordinates or three augmented coordinates reject the selected
negative. However, every augmented pair accepts this erodible I_16
witness. At n=50 the selected nonerodible witness requires four positions
even with prefix masses. Seek scopes of at least four positions and prove
that their combined graph has sublinear bags, or extend the obstruction
to an infinite family inside the combined promise. Merely upgrading all
pair tests to all triples is now ruled out on the full domain.
ML can suggest scope patterns; its full-lap labels remain diagnostic
cost until an independent construction theorem replaces them.

The [recombination method](../../scope-recombination.md) now gives certificates
against every exact scope layout at a fixed width. Canonical states that
agree outside two separated blocks, but whose splice is foreign, force
a graph edge between those blocks. Contracting consecutive blocks and
checking graph-minor degrees proves bag-size lower bounds: eight at n=48
on the full domain, and six at n=32,40,48 even on E intersect I_16.
These finite bounds vary nonmonotonically with n. They do not establish
an asymptotic obstruction. Filling the forced graphs also fails as a
sufficient layout rule: at n=16 one eight-coordinate-bag layout has a
492-state strongest-table hull versus the canonical 466. A full positive
lap supplied these layouts and labels. Retain forced edges as necessary
constraints; do not treat the learned graph as a completed constructor.

The finite graph audit has 96 constructor profiles, 83 complete and 45
canonical (mostly small cases). Ten explicit layouts at n=17 and n=20
are rejected against the certified suspension bound without computing
those periods. Other capped cases are inconclusive. Those earlier checks
are layout rejections; the recombination certificates above are the new
lower bounds applying to every graph in the stated model.

The newest [mass refinement](../../mass-bounded-filter-complexity.md) improves
the sufficient static span to w=o(n), and the temporal tree target to
b+h=o(n). Static synthesis costs poly(n) exp(O(w log(1+n/w))), with
the analogous expression for k=min(n,b+h+1) on trees. Cone enumeration
now visits only bounded-mass words; recursive context assembly rejects
mass above n before expanding it. Both changes are verified.

The [finite span audit](../../window-hull-spans.md) is stronger evidence against
assuming local exactness from random negatives: minimum spans are 25 at
n=27, 34 at n=40, 45 at n=50, and 65 at n=69. The minima at 27, 40,
and 69 also hold inside
the combined erodible and sixteen-zero suspension promise. These are
finite results, not a uniform linear-span lower bound. The next structural
target is an infinite-family correlation obstruction, or different global
features with a proved countable interface. A random chain of individually
sound local filters cannot reject their shared blind-spot witnesses.

The user proposes faster canonical orbit membership tests. The new
[static-count identity](../../canonical-membership-counting.md) makes this
route sufficient without phase coordinates: if p is the canonical set
size and M its number of terminal-one states, then epsilon=M mod 2 for
n>=2. Root anchoring and terminal preservation of the proved reflection
pair every other phase. Thus the full pulse count needs only two static
set counts. A membership route may bypass the saved hard clock queries
entirely; it need not compute their endpoints or waits.

A fast point test is only part of the requirement. Seek an exact
countable representation of the canonical set, with subexponential
construction and aggregation costs. An efficiently evaluable predicate
queried on every Catalan state, an invariant superset, or an index built
from the entire root cycle does not satisfy that requirement. ML can
suggest membership rules, but negatives should include erodible inputs
inside the certified section suspension, not just easy color failures.

The user's newest direction is to relax invariants into sound filters
with false positives and chain them. The [weak-filter analysis](../../lax-filter-cascades.md)
supports this: require restricted allowed feature values on the canonical
orbit, not conservation of each value. On the sixteen-zero section,
all-pair allowed-value constraints followed by one return isolate the
complete canonical set at widths 34 and 40. At width 50 the same family
has at least 23,007 adversarial false positives despite rejecting every
sampled negative. The first 32 challenges leave within two returns;
there is no uniform two-return bound. Complete positive laps supplied
these pilot tables, so their construction is not accelerated.

The current concrete target is a low-diversity feature family with
complementary rejection coverage and a proved short exit bound for false
positives. Count surviving states or prove a small superset bound, rather
than multiplying marginal error rates. A shared blind spot survives any
random chain from a family that never rejects it. Explicit uniformly
random raw-state hash whitelists need expected total storage proportional
to p_n for constant rejection probability; structured features can escape
that interface by having much smaller canonical diversity.

There is now a constructor for window filters checked at times 0,...,h:
close their time-h+1 projections from the first h+1 root states. It builds
the least invariant represented domain in exp(O((h+2)w log(n+1))) bit
operations, without a supplied orbit. This gives the sufficient target
(h+1)w=o(n/log n), improved by the inverse-cone theorem below. Longer time
checks strictly improve some finite domains, but no such asymptotic bound
is established. A separate sufficient route is a provably
subexponential-size sound superset: that alone bounds the literal root
simulation, even with false positives left in the set.

The [survival follow-up](../../temporal-filter-survival.md) gives an exact test
of the horizon hypothesis: the narrowest canonical window hull must
contain no foreign cycle, and its longest finite escape time must fit
the proposed horizon. At every width 16q, 34^q noncanonical states pass
all single-time consecutive-triple tests forever. Span w<=3 therefore
cannot work for any horizon on the full domain. These witnesses fail
erodibility and the sixteen-zero suspension filter; do not substitute
this result for an obstruction on the promised domain.

The finite audit also finds erodible suspension witnesses requiring
434 and 454 sweeps to fail span-four filters at widths 20 and 24.
Section returns could reduce the required horizon, but their symbolic
aggregation cost must be proved before using that smaller horizon.
Joint temporal patterns are a distinct, stronger feature family: at
width sixteen, (1,1,4,3) at the eleventh coordinate never occurs on the
canonical orbit but does occur on the quiet false cycle. All its unary
histories of length at most three do occur canonically.

The [joint-history compiler](../../joint-history-constructor.md) is now
implemented and proved for the ordinary sweep. A column-wise diagram
checks the constrained time layers and generates the extra image layer
directly. Final carrier checks and backward coaccessibility ensure exact
counts and image projections. Root-seeded table closure gives the least
invariant represented domain, with synthesis and bit costs bounded by
exp(O(w(h+1) log(n+1))). The newer inverse-cone theorem below reduces
the representation target to static span s=o(n) after the mass refinement; the old joint
area condition is sufficient but no longer the best known criterion.

The richer class strictly improves some finite domains: at width eight,
(w,h)=(3,4) gives exactly 30 states instead of the independent-time
constructor's 300; at width twelve, (4,2) gives 3,576 instead of 36,244,
still above p_12=34. Six parameter choices at widths 17 and 20 are
rejected using the certified suspension bound. Capped cases at 32 and
50 remain inconclusive. Do not infer an asymptotic area bound from these
finite successes or call a completed superset an exact orbit.

Transferring the compiler to F=P^31 A^435 E is a separate problem.
E(a,z)=J^a(0,z) has a variable injection count up to the residual width;
literal unrolling introduces linearly many time layers. A polynomial
point evaluator is not a bound on symbolic interface size.

The new [section-transition theorem](../../section-transition-rank.md) now
excludes subexponential universal exact linear/read-once tables for E
and F, in every order and binary tree of individual positional-binary
bits. An identity E(R_(k+1)||y)=1^k||A(1||A^k y) embeds the existing
power-rank witnesses; a positive buffer preserves the varying data
through all fixed post-sweeps. The resulting lower bound is
2^(N/324-O(log N)) in residual width N. Supplying the head or duration
does not help: every witness input has the same values. General tensor
networks retain the corresponding exponential universal contraction
interface, although their graph descriptions can be polynomial.

Do not continue searching for a universal exact table within those
representations. This is not an obstruction to all filter compilers:
the witnesses have no proved erodibility or canonical-membership promise,
and a filter projection need not retain the entire transition. The
constructive section target is a domain D and a direct procedure for
counting D and projecting F(D) into the chosen features, with synthesis
and aggregation bounds. A proved restricted-domain decomposition or
an implicit method outside the covered classes could supply it.
The ordinary-sweep static-span theorem remains the other primary
target; no period-growth assumption is needed for either route.

The [hierarchical filter constructor](../../hierarchical-mass-filters.md)
now gives a second controlled representation class. Each node of an
ordered interval tree records its child masses and b boundary cells.
Mass, prefix deficit, and b+1 input boundary cells suffice for exact
subtree counting. The inverse sweep changes block masses through local
boundary fluxes, so a downward context pass computes image features
exactly. Root-seeded closure costs exp(O((b+1) log(n+1))) bit operations,
including construction, independently of block lengths and tree depth.
Canonical representability with b=o(n) suffices after the mass refinement;
fixed b would give a polynomial counter. Neither promise is established.

The same investigation rules out mass-only static filters much more
broadly: at every width 16q, one noncanonical state matches canonical
two-adjacent-interval masses at every placement. Any sound conjunction
or random chain of these static tests accepts it. For trees built from
balanced sixteen-cell blocks with b<=5, invariant closure contains
exponentially many foreign states, at least 2^q. All these witnesses are
nonerodible and fail the sixteen-zero suspension above width sixteen.
Do not extend this result to the combined promise or to joint temporal
features.

The [temporal extension](../../temporal-tree-filters.md) now implements joint
boundary and mass histories. Initial cut cones determine all observed
times, giving total construction and counting cost
exp(O((b+h+1) log(n+1))). Context-conditioned counts glue unique input
words, and coaccessible static support restricts interface guesses.
The mass-refined sufficient representation target is b+h=o(n), still unproved.
Finite successes include exact isolation at n=5,b=0,h=1 and n=6,b=1,h=1;
larger completed domains still contain foreign cycles.

On trees built from balanced sixteen-cell blocks, b=1,h=13 still forces
at least 2^(n/16) foreign states after closure. Nine finite certificates
give further failing parameter choices. The witnesses are nonerodible
and outside the sixteen-zero suspension above width sixteen. A countable
erodibility restriction, different layouts, larger controlled boundary
or horizon parameters, and different features remain possible escapes.

There is also a dominance theorem for local joint windows: every
invariant (w,h) domain is representable by static windows of span
s=min(n,w+2h). A supplied predicate compiles to A^h D, with a separate
local terminal test preserving the original count; invariance makes
A^h D=D. Thus the least static root domain S_s is contained in the least
joint domain J_(w,h). At n=12,w=4,h=2, this improves 3576 states to the
canonical 34. The optimal cone span over joint-window representations
equals the optimal static span. Seek a static s=o(n) theorem
instead of treating joint window area as an independent missing bound.
Neither cone compiler covers the induced exchange map.

The [window-support constructor](../../window-support-constructor.md) now gives
an asymptotic mechanism that includes construction. For consecutive-window
tables of span w, exact symbolic image projection and monotone closure
from the root take exp(O(w log n)) bit operations. The result is the least
invariant window-representable domain containing the root. It equals O_n
if and only if O_n has that representation. Therefore an existence proof
with w=o(n) would yield the desired counter automatically via the mass bound, without
an orbit-trained table or an additional synthesis algorithm.

This remains conditional: no sublinear span bound is proved. Span three
at width sixteen gives 5,646,040 states; span six gives 46,332, while the
period is 466. These cardinalities match known larger invariant domains;
they do not demonstrate new root isolation. The constructor can reject a representation before reaching
its fixed point when its forced domain exceeds a certified upper bound
on p_n. It rejects span six at widths 17 and 20, and span three at widths
32 and 50, without computing those root orbits. Span-six checks at 32 and
50 hit their explicit DAG-edge cap and establish no representation
conclusion. Do not extrapolate these finite outcomes to an all-width
span lower bound or call a completed abstract domain the canonical set.

For the static subclass, seek a proved subexponential span bound or a
uniform obstruction excluding that regime. Arbitrary distant
tuple constraints and hidden-variable encodings are different classes;
the projection/counting complexity must be re-established if using them.
ML can help propose structure or coordinates, but a larger learned table
is not needed to construct this particular least fixed point.

There is now an exact polynomial filter: every cycle in the certified
sixteen-zero suspension meets its section within n+449 forward sweeps.
Decoding a hit reduces the remaining membership question by sixteen
cells. Missing the section certifies nonmembership. The invariant union
has size C_(n-15)+465 C_(n-16); it is still exponential and much larger
than the canonical cycle. The cold fallback follows the smaller query
cycle and reports undecided on a return-budget exhaustion.

At width 50, a complete section index stores 936 states instead of
439822 physical states, but constructing it still executes 439821
lower-dimensional sweeps. The saved canonical input and its known
erodible lookalike both survive the suspension filter. The index
distinguishes them; the cold lookalike query exceeds 1024 returns.
Three other erodible root-colored nonmembers are rejected by the filter.
All canonical memberships through width eleven were independently
checked, as were eight larger queries against a fresh physical root lap.

The parity identity already removes midpoint replay from a new scalar
control and powered midpoint access from the symbolic aggregate counter.
The endpoint/run counters also drop their section-time/interval lists.
The scalar width-50 run saves 219911 sweeps. These are verified finite
savings; no subexponential membership constructor or counter is proved.

The first [countable supervised pilot](../../countable-membership-learning.md)
has now been run. Integer occupancy/prefix-threshold trees support exact
two-count aggregation in O(L n^3) additions and exact sweep-invariance
checking in O(L^2 n^4), for L accepting leaves. Both constructions avoid
state enumeration once the tree is supplied. The known chi=0 tree passes
the full width-50 invariant check, so the verifier has a nontrivial
large-domain positive control.

The learned predicate is not useful yet: its selected 128-leaf tree has
31.45% balanced held-out error and reverses the saved width-50 hard pair.
All negatives in this experiment are erodible and inside the suspension,
so the old filters cannot repair these errors. Its raw accepted-set count
is wrong at all 26 tested widths; these raw counts do not include an
intersection with the promise domain. Explicit sweep-edge witnesses show
noninvariance at every tested width. Larger leaf caps worsen validation.

Do not scale this same fit or promote classification accuracy to a
counting result. Reuse the exact counter and verifier for a new structural
candidate, such as a proved recursive membership decomposition. Even a
successful invariance check must be supplemented by root isolation and a
cheap constructor; it may otherwise count a union of unrelated cycles.

The [leaf-partition certificate](../../leaf-partition-obstruction.md) strengthens
this stop condition. The frozen learned tree has 73 active leaves at every
n>=65. Finite spanning witnesses at widths 65 and 66, extended by a
two-one padding identity, connect all these regions. Hence every invariant
function of that leaf ID is constant. Self-loop witnesses also exclude
nonconstant exact autonomous factors through the same encoding. Taking
the smallest invariant union of leaves containing the root gives all C_n.

This all-width statement is on the full Catalan domain. A separate exact
collision at width 50 covers the conditional use: canonical phase 27593
and the saved noncanonical lookalike share leaf 98, and both are erodible
inside the sixteen-zero suspension. No output relabeling after those
filters can distinguish them. Do not pursue relabeling or invariant
closure of this frozen partition. Refined/different partitions and new
structural predicates remain open; the result does not exclude the
whole threshold-tree language or provide a period growth lower bound.

The [boundary-window theorem](../../boundary-window-obstruction.md) goes beyond
that particular model. For arbitrary exact functions of first k and last
l cells separated by at least three hidden cells, invariance forces
suffix independence at every prefix with surplus at most m-2, where m
is the hidden width. Consequently a root-containing invariant accepted
domain has at least C_(n-k) states. Explicitly enumerating it remains
exponential for k=o(n), even when only three cells are hidden. The
sixteen-zero suspension comparison rules out exact canonical membership
from the first 11 and last n-14 cells at every n>=23. This needs no
period-growth assumption and imposes no model-size restriction.

The all-width proof uses the full Catalan domain; a forcing pair with
erasure cores zero and six prevents silently restricting that proof to
erodible inputs. The separate width-50 collision is valid after both
filters: `1^50` is canonical and `1^32 || (3,0,0) || 1^15` is not, although
both are erodible and enter the sixteen-zero section within 451 sweeps.
A fresh full root lap checks their memberships independently of the
section index. Every function of their common first 32 and last 15 cells
therefore fails on this promised pair.

The next constructive candidate must preserve interior order or prove
that its replacement coordinates retain the needed information. Favor
a recursively defined canonical predicate with exact composition and
state-count rules. Use ML to propose those rules and explicit negative
pairs to refute them, with the constructor and aggregation costs charged
from the outset. A faster point test alone still leaves the counting
problem. The boundary theorem does not exclude full-state threshold
trees, arithmetic predicates, or different countable embeddings.

The [recursive-invariant theorem](../../recursive-invariant-obstruction.md)
now makes a further restriction precise. The ordinary sweep A and the
leading-one return F=E P are jointly transitive on C_m at every width.
The induction lifts a lower A move by upper A^-1 F and a lower F move
by an upper A section excursion. Therefore any common invariant is
constant. An upper invariant whose leading-one restriction uses only
the complete ordinary child orbit label is also constant. This holds
at each fixed width; large exact base tables do not avoid it.

Thus do not try to compose only invariant child summaries, even if they
include all child invariants. At width 50 the two inputs `1^32 || 1^18`
and `1^32 || R_18` have identical constituent orbit labels but opposite
canonical memberships. Both full inputs are erodible and inside I_16.
The general theorem uses the full Catalan domain; this filtered collision
is checked separately. Hidden recursive states retaining phase, and
summaries for actual induced return maps, remain outside the obstruction.

The closure consequences are exact. Prepending one followed by sweep
closure generates all C_n; appending one generates E_n, which already
contains 2^(n-1) root concatenations. Explicitly compiling either family
is exponential and does not isolate the root cycle. The root-block
language itself misses an erodible width-11 cycle. On the width-50
canonical cycle it has just ten visits, but its longest return is p_50-59.
A small section count alone has not simplified that clock.

The next candidate needs phase-sensitive composition or a provably closed
family of induced-map types, with exact cardinality rules. In particular,
do not replace an induced E P orbit question by an ordinary smaller A
orbit question. The previously failed parameter-family closures still
apply; the new theorem supplies a structural reason that simply reusing
ordinary orbit invariants cannot repair this step.

The [shared-factor obstruction](../../joint-factor-obstruction.md) now excludes
one phase-sensitive implementation of that proposal: an explicit common
autonomous table for A and E P. Joint transitivity makes all representation
fibres equal. Retaining an exact root marker or the step weight x_0+1
forces a singleton fibre and therefore C_n distinct representation values.
This is an unconditional exponential bound for explicit tables and their
constructors, independent of period growth. Restricting to a joint-closed
root-containing domain does not help, because that domain is all C_n.

For a common factor retaining only canonical parent membership, the
fibre size must divide gcd(C_n,r_n), where r_n is the number of leading-one
visits in the physical canonical orbit at width n+1. The completed
width-50 lap gives r_49=104832 and gcd=468, forcing at least
1088786848674395594133779 factor values. The width-49 child lap separately
hit its two-million-sweep cap; it supplies no child-period conclusion and
is not needed for this completed parent-count bound.

Finite phase profiles at lower widths 3 through 39 need the full lower
canonical phase period except at width four. Their membership readouts
are nevertheless sparse: two marked phases except for four marks at width
six. A large autonomous phase-state count is not an arithmetic-description
lower bound. The observed two-mark pattern is not proved at all widths;
neither it nor an already supplied phase coordinate is a cheap constructor.

Prioritize a representation specific to the actual return map, or a
lossless arithmetic encoding with an efficient aggregation mechanism.
Separate operator-dependent representations need proved conversion costs.
Scheduled partial interfaces and aggregate clock identities remain outside
the common-table theorem. Do not introduce another explicit shared quotient
and assume that additional finite phase states will make it subexponential.

The [potential correction theorem](../../potential-factor-obstruction.md)
now closes a weaker rooted-counter interface too. If the common factor
preserves integer root-visit counts only up to an arbitrary state
potential, the unit total on the canonical cycle forces winding one,
and zero totals on the other cycles isolate its fibres. Joint
transitivity then makes every fibre a singleton. With rational quotient
charges whose common denominator is B, fibre size instead divides B;
B=exp(o(n)) still leaves an exponential table. This restricts B itself,
not its bit length or each individual denominator.

For duration alone, potential compression is equivalent to retaining
the F-cycle mean duration. Explicit mean computation and common
refinement through width twelve again yield C_n states for n=3,...,12.
Width two is a genuine one-state rational-clock countercontrol. Do not
extrapolate these finite checks to a duration-only all-width theorem.
The mean computation itself enumerates complete cycles and supplies no
cheap constructor. A new approach should compute static canonical counts
directly or use a scheduled/return-only interface, without assuming that
a shared rooted integer counter can be compressed by a potential.

The user's renewed orbit-average suggestion led to an exact
[checkpoint clock defect](../../checkpoint-clock-averages.md), with
5/2 <= mean(c) <= (n+7)/3 for the leading-one return on C_n. Every
upper-equality cycle is a rotation of three parameters in {0,...,4};
there are only 125 such states, at widths 5 through 17. This finite
support cannot give the missing all-width duration-only factor bound.
The lower equality class is large and contains unrestricted A^5 tail
dynamics, so even globally minimum mean and the entire clock stream
do not determine the full period. Its physical witnesses are shielded,
not canonical. Do not replace the unknown canonical return count and
defect sum by a fitted homomesy: the width-50 audit still pays for
104832 return steps and its upper defect is positive at all but two.
A useful new cocycle must supply a canonical aggregate without that
traversal and retain enough information to determine the count.

The [prefix-flow obstruction](../../prefix-flow-obstruction.md) rejects one
aggregate relaxation outside that deterministic-factor interface.
Stationary edge counts between k-cell prefixes admit an erodible-witness
root circulation of length n+p_(k+1)-(k+1). The physical lower bound
p_n>=2n-2 makes this strictly false at every sufficiently large width
for fixed k. Taking k=n-2 and using the same lower bound proves failure
at infinitely many widths even with only two hidden cells. Fractional
flows, integer flows, and maximum-root-density formulations all have
the same shortest-cycle optimum and inherit the obstruction.

This strengthens the older prefix-bound result, which showed a large
gap to a loose upper bound. The new construction gives explicit false
minimum returns, and all its edge witnesses survive an erodibility
promise. Do not treat local stationarity plus a unit root count as a
characterization of the canonical occupation measure. A new nonlocal
compatibility constraint must exclude the inconsistent hidden suffixes.
Encoding all phase compatibility in an explicit positive-clock graph
requires at least one vertex per canonical visit, or p_n/W vertices
when each retained step represents at most W physical sweeps. Direct
canonical-set counting and implicit arithmetic methods are not ruled out.

The [pair-marginal theorem](../../pair-marginal-obstruction.md) extends the
failure to observations spread across the entire sequence. For every
n=16q+r, q>=1 and r in {0,1,2}, an eight-state canonical cube supplies
an integer occupation measure of mass p_n-36 that satisfies stationarity
of every unary and pair observable. Its weights are 0,1,2. A separately
verified rational profile satisfies 0<=mu<=1 and has mass
p_n-91544/287. Both are supported on the true canonical orbit, so better
domain filtering cannot repair this particular relaxation. The integer
profile also preserves terminal parity; at n=16q both profiles retain
the exact terminal-one count. Rescaling the bounded profile gives
strictly positive weights at most one, integer total p_n-316, and the
correct terminal parity at all three remainders. Integral aggregate
readouts and retaining positive mass on every canonical state therefore
do not repair the fractional relaxation.

The all-width proof repeats an independently evolving sixteen-cell
block for a certified finite time interval. It is not a numerical
extrapolation. The same cube excludes exact phase potentials that are
sums of arbitrary pairwise functions, even with unlimited tables.
Do not scale pairwise moment or pairwise additive-potential fits and
assume they can supply an exact counter. A triple observation at cells
(2,8,11) rejects these certificates, but that does not establish a
useful third-order hierarchy. A new constructive mechanism needs
higher-order compatibility with controlled construction and counting
costs, or an exact Boolean set representation. Simultaneously imposing
integrality and the bound mu<=1 remains outside that particular theorem.

The [Boolean follow-up](../../boolean-pair-obstruction.md) now supplies genuine
sets, not weighted measures. For every n=16q+r, r in {0,1,2}, disjoint
orbit-segment exchanges give a root-containing set of size p_n-178 with
all unary/pair marginals stationary. At n=16q the terminal-one count is
also exact. This infinite family inserts states from two nonerodible
cycles, so an erodibility filter excludes it. A separate width-fourteen
certificate has 126 distinct erodible states instead of the true 198.
Its terminal count is 44 instead of 12, so the correct parity is also
preserved. Thus Boolean weights, erodibility, and a supplied correct
epsilon are not universally sufficient for pair-balance counting either.
An infinite erodible family or an erodible certificate preserving the
exact terminal count has not been established by these certificates.
They also do not refute the stronger erodible sixteen-zero suspension
promise used by the membership-learning experiments.

Do not scale the full-domain Boolean pair-balance optimization as an
exact counter without a new compatibility condition. Even Boolean
weights supported entirely on the canonical orbit fail at
[width 28](../../canonical-trade.md). Supplying O_n
cheaply would already solve the static counting problem, so that promise
alone is not a constructive algorithm. Prioritize an exact countable
predicate or a specific higher-order constraint with controlled cost,
and test it against both arc-exchange certificates. Merely increasing
the observed interaction order has no established subexponential bound.

## Updated ARRIVAL alternative and queue obstructions

The other agent's report supplies an independent physical-payload proof
of the same parity identity. Its newer external algorithm was checked
against the primary paper: the October 2026 ARRIVAL preprint gives
`2^O(N^(1/3) log^(2/3) N)` time. A faithful O(n^2)-vertex construction
would therefore suffice, without a treewidth hypothesis. See the
[budget update](../../arrival-budget-update.md) for the model promises and
transfer of the existing exact marked-edge counting reduction. The
threshold implementation now guarantees sink reachability for every
query vertex under its terminating-run promise.

This changes the size budget, not the correctness requirements. The
old Omega(n) bound per private variable-mass gadget no longer excludes
a quadratic total by size alone. The [isolated mass upper bound](../../rotor-readout-obstruction.md)
now matches it: a clock modulo lcm(1,...,B), plus a static mass label,
implements every positive pair mass through B with O(B) switches and
an external arithmetic decoder. The reachable clock uses exactly the
earlier necessary ceil(log2 lcm) switches. A neighboring gate must change
both the mass label and the phase encoding consistently; no such write
protocol or compositional invariant is provided.

The follow-up also identifies a stronger interface obstruction. On a fixed
binary rotor graph, equal total entry multiplicities give exit-count
differences at most R between two initial memories. Thus H repeated reads
of an unchanged bit need R>=H, despite arbitrary persistent scratch,
nonunique encodings, and a graph tailored to H. Constant-error reading
still requires linear space. A reusable positive pair gate that reports
reset versus forward needs R>=floor(H/2)-floor(H/3); no finite gadget
works indefinitely. These are finite-horizon consequences of the standard
harmonic rotor potential, not extensions of the old unique-code argument.

Large complementary token reservoirs do not automatically repair this
readout interface. With affine token initialization and literal amplified
outputs, an affine input relation cancels the harmonic input contribution.
Producing Q copies of AND requires at least ceil(Q/2) switches even with
input-dependent rotor initialization, and Q with fixed initialization.
The positive Snaperz left-output witness gives Q and 2Q respectively.
The stronger canonical-only sweep witness uses R_n, A(R_n), and A^-1(R_n):
their affine relation has output-head contrast n and coefficient norm
2(n-1). Thus arbitrary rotor initialization still requires at least
ceil(nQ/(n-1)) switches for literal Q-fold head output; fixed initialization
doubles the numerator. This is an all-width canonical statement, not an
assumption about period growth. Unamplified gates, nonlinear token encodings,
internal edge-count readouts, and scheduled constructions without the
amplified affine interface remain outside these bounds. Nine focused tests,
an exhaustive 15,890-graph audit, and the isolated construction through
B=256 accompany the proofs; 407 related tests pass.

The [recurrent readout theorem](../../recurrent-rotor-counting.md) now separates
two construction targets. An indefinitely reusable canonical simulator,
with internal root and terminal-one observables, has a polynomial exact
readout: solve (2I-B^T)f=e_entry, form their mean rates rho and sigma, and
return p_n=1/rho, v_n=sigma/rho. Thus even exp(o(n)) total graph and
observable description size is sufficient if uniformly constructed in
exp(o(n)) work. No ARRIVAL oracle is needed under that stronger promise.
Arbitrary one-shot first-hit simulations still need the earlier readout
reduction and solver budget; reconnecting a halt does not establish reuse.

This provides a concrete relaxed-invariant target: a port observable may
equal the desired visit indicator up to a boundary-potential difference.
The error cancels on a recurrent memory cycle. Search for compact formulas
with local proofs; an arbitrary potential table on an already known orbit
would hide the computation. A numerically consistent rate is not a
faithfulness certificate. Twelve paid canonical controls verify this
signed-observable interface using 260 source sweeps, with no construction
speedup. The all-graph audit checks actual port traffic, not only periods,
on every recurrent cycle through three switches. All 415 related tests pass.

There is also a new all-width restriction on the register target. If the
data charge is affine in occupancies and the remaining changing bits are
autonomous modules each called once per sweep, their combined period M
must satisfy p_n | lcm(n,M). Two explicit root-neighbor transitions prove
the bound, without unique codes or a branch-output port. The clock must
contain each full prime power of p_n whose exponent exceeds that in n.
No number of independent power-of-two clock bits repairs the width-three
case p_3=5. Do not resume that interface by adding larger independent clocks.
Joint nonlinear data/control charge, or data-dependent clock activations,
remain outside the theorem.

The [prefix-aware pair-charge extension](../../pair-charge-clock-obstruction.md)
rules out a tempting nonlinear repair. Replace affine occupancies by a
sum of arbitrary functions of one or two augmented cells (occupancy and
prefix mass), with any distances and any abelian coefficient group.
At every width 16q+r, r in {0,1,2}, an integral fourteen-state relation
has time moment four and cancels all these features. Hence the data's
constant charge increment h satisfies 4h=0, and autonomous clocks still
must supply p_n | lcm(4,M). Their period must carry all odd prime powers
of p_n, not merely those missing from n. No graph size or unique-code
assumption is used. Prefix-sum or Dyck-height nonlinearities alone do
not repair this additive pair interface.

The same relation excludes real scalar counting potentials of the form
alpha*root_indicator + V(Ax)-V(x)=1 when V uses those features. This is
also a warning about how to evaluate higher-order learning: at width
sixteen, three-occupancy indicators have row rank 466 on the canonical
orbit and can interpolate arbitrary labels. A paid exact phase fit has
458 terms. Transferred to the first sixteen cells at every width 16q,
q>=2, it passes 436 initial unit-increment tests before failing on sweep
437. A proved block lift and an eighteen-cell two-step cone establish
that failure uniformly, without computing the larger periods. The fit
uses the complete source orbit and is not an algorithmic improvement.
Future ML validation must cross block interactions and other changes in
the observed dynamics; holding out widths while staying inside this
common prefix is insufficient. Six focused tests and 161 related tests pass.

The bounded [tree-memory construction attempt](../../tree-charge-obstruction.md)
also fails. The same integral relation cancels arbitrary functions of
each node's degree, prefix mass, parent and subtree endpoint jointly,
and arbitrary functions of each Dyck position's bit, height and matching
partner jointly. A rightmost-leaf graft proof lifts this cancellation to
every width 16q,16q+1,16q+2, again forcing p_n | lcm(4,M) when other
memory consists of autonomous clocks. This includes injective parent
pointer and ancestor-indicator encodings: retaining the full tree does
not remove the charge constraint. The theorem permits arbitrary graph
size and descriptor functions; it does not cover nonlinear depth or
joint descriptors at multiple nodes. An explicit nonzero depth trade
guards that limit. Six tests and an independent geometry/lift audit pass.
Do not expand this feature catalogue or fit another paid phase as the
next step. Reopening the rotor construction requires an explicit fixed
update using joint data/control geometry or data-dependent activation;
none is currently supplied. The general canonical simulator remains open.

The [stateless streaming obstruction](../../streaming-rotor-obstruction.md) now
restricts data-dependent control implemented as reusable query modules.
In a quiescent rotor network, two query words with the same aggregate
input vector have identical total port traffic and final memory.
Therefore a history-independent query answer, even with an arbitrary
telescoping memory correction, must respect every integer relation among
input codes. On a finite input alphabet this is a rational linear-span
condition. Arbitrary internal feedback does not remove it.

Consequences include a two-query impossibility for separable dual-rail
AND and a four-query impossibility for full-sweep outputs encoded by
prefix-aware pair features. All inputs in the latter witness are canonical,
but their order is unrestricted. A separate block-separable witness uses
two actual four-step canonical histories from different starting phases;
its two code groups each contain about half the cells, with arbitrary
nonlinear encoding inside each group. Equal initial component memory at
the two starting phases is required. A root-evolved retained memory may
differ and remains outside this query-service theorem.

Time-dependent affine codes do not provide a free generic replacement.
For H independent bit-pair inputs, computing their total AND count forces
2^H distinct aggregate injection vectors. With N input sites and at most
2^N total tokens, H<=N(N+1), even allowing arbitrary final decoding of
the aggregate traffic and memory. A one-switch ternary timestamp control
works with Theta(H) input bits and external decoding iterations. Thus a
generic exponential-horizon query compiler cannot supply a subexponential
construction through this interface. This does not assume exponential
canonical periods or independent inputs along the actual Snaperz orbit.
The audit checks all 265 graphs through two switches, canonical witnesses,
and paid positive controls; eight focused tests and 201 related tests pass.

A useful next construction should target those surviving interfaces,
including shared occupancy and changing pair mass, with internal markers
or compact telescoping marker certificates. Data-dependent control must
be genuinely coupled to the retained state or exploit the canonical
schedule; it cannot be supplied by the excluded stateless query modules.
The construction must avoid silently
inserting a reusable read port, amplified affine-token gate, or orbit-sized
transaction table. Increasing the old wiring search or implementing a full
solver first would not supply the missing construction.

The [queue theorem](../../queue-arrival-obstruction.md) excludes every fixed
halting abelian network with nonnegative additive input and monotone
absorbing-count output, irrespective of its size. A fixed controller
does not escape this interface. On canonical initial states, a single
extra input can suppress all n eventual departures. For the same root,
arrival ticks 1 and n both terminate, but the later input finishes two
ticks earlier; tick 2 instead produces a full-width noneroding core for
n>=3. The supplied finite-to-infinite example alone did not establish
nonmonotonicity of completion time; the two finite runs do.

The primary membership target is unchanged: construct and count the
exact canonical set cheaply. For ML, compare canonical points with
noncanonical erodible points surviving the same suspension filter, hold
out entire cycles and widths, and distill any success into a countable
rule. Mere separation by an already known invariant or a high held-out
accuracy does not certify an exact counter. Prefer new rule forms over
scaling the failed conserved-score predictor.

## Previous: conditional clock rules with the full ordered state

The [surplus-prefix experiment](../../inverse-silence-counting.md#6-exact-extension-to-surplus-prefixes-and-deficient-suffixes)
now computes the saved scalar waits using arbitrary nonnegative prefix
masses, rather than only balanced Catalan cuts. A second exact case uses
the fixed inverse boundary `(1,0)`: when the standalone suffix has leading
zero, wait for prefix overflow to two. These exhaust the inert boundary
inputs. Cache keys retain the event threshold. Complete counting uses the
all-one section marker and its shifted midpoint, since unbalanced jumps
can skip the root itself.

The cold largest normalized wait still requires 96075 literal leaves
plus 73790 catalogue sweeps at b=12 with zero boundaries, or 97060 plus
81534 using both inert cases. It does reuse actual events of clocks
56715 and 56714, independently replayed. This is a finite improvement in
gate work, not a new arithmetic formula for that long clock. All variants
remain slower than literal evaluation. At full width 50, the all-inert
b=12 counter uses 3.76 million gates versus 32.3 million scalar gates,
but takes 6.54 versus 1.19 seconds and retains 21.8 million logical state
coordinates. At width 35, the same larger catalogue costs nearly a
million construction sweeps and loses even on gates.

The generalized clock ledger remains exact for every tested configuration:
literal leaf time plus actually reused cached clock equals physical time.
Choosing different inert cuts, adding surplus prefixes, or using a larger
small-block catalogue does not change that identity. Do not pursue larger
caps alone. A new rule must bypass long elapsed time, prove enough event
reuse to control total construction, or aggregate section visits without
enumerating them. The original long clock is now independently computed
by another exact mechanism, but its subexponential evaluation remains
unresolved. Full-state conditional arithmetic remains open.

The [steady-input reduction](../../forced-clock-latch.md) now gives a precise
test for another proposed simplification. Under unit right input before
each inverse sweep, an appended positive cell has value
`b+min(t,tau_0(u))`. Its eventual constant therefore contains the entire
original waiting time. Every erodible input eventually has a straight-line
driven trajectory with an injective frozen deletion-gap suffix; obtaining
that suffix is still a first-hit computation. The literal largest-job
capture uses 293548 steps for the 293547-step wait. All normal forms and
core identities were independently checked through width nine.

Do not treat constant forcing, a compact eventual form, or an observed
plateau as a cheap constructor. Computing its final coordinate at the
binary-encoded horizon C_n in subexponential total work would solve the
scalar query, so this remains a valid target if an independent arithmetic
method appears. The construction only reduces the clock query; it does
not transport the closed period and midpoint to the driven system. The
bounded homogeneous-timer probe likewise supplies no general affine
clock rule or reason for a larger parameter sweep.

The [invariant pilot](../notes/returns/return-learning.md#invariant-pilot-complete-cycles-reject-the-learned-conserved-score)
has now executed the proposed multi-trajectory experiment. It fixes
erodibility and both known colors, uses complete cycles, and penalizes
full-cycle variation rather than adjacent-step disagreement. Three
frozen GRU fits yield no conserved quantity: the selected score has
within-cycle fractions 0.509 and 0.582 on widths 12 and 13, and its
distilled Boolean rule changes on 1128 and 3254 edges. The training
objective is also far from solved, so this is not a capacity lower bound.
Do not scale the same predictor without a concrete new rule language.

The learned rule mostly uses terminal cells. A separate exact
[suffix-factor theorem](../../suffix-factor-obstruction.md) rules out every
nonconstant autonomous factor of the last n-2 occupancies on all C_n,
with arbitrary nonlinear encoding and update. Explicit same-output
completions remove one observed coordinate at a time. The final n-1
occupancies are lossless, so this is a sharp information threshold.
On the canonical cycle, the consecutive suffix alias R_n, A R_n already
forces constancy. The full-domain induction does not preserve erodibility;
the all-width erodible joint-color extension remains unproved despite
connected projected graphs through width thirteen. This theorem does
not rule out the full-input neural model, conditional updates, histories,
or direct clock prediction.

The next useful candidate must include a proved arithmetic advance or
dimension reduction and compute an exact endpoint/clock on the saved
expensive jobs. Invariant discovery remains possible with other forms,
but this experiment supplies no positive formula to promote into a
counter. The asymptotically cheap evaluation of the 293552-step wait
remains the immediate unresolved target.

The [bit-layout and tensor-interface theorem](../../bit-layout-rank.md) now
closes arbitrary input/output bit-order escapes for universal exact
power/event tables in fixed-width positional binary. The earlier
[paired-cell construction](../../layout-independent-rank.md) transports values
2 and 3; only one bit per data cell changes. Every order or binary tree
of all individual bits therefore has a cut with an exponential identity
minor over every field. Separating input from output, splitting bits of
one occupancy, position-dependent factors, and choosing a different
layout for each dyadic power do not remove this obstruction.

The same cut-factorization argument applies to any universal tensor
network with each physical variable supplied at its own selector tensor.
Every binary contraction tree has a balanced selector cut whose product
of boundary dimensions is exponential. This bounds dense intermediates
and explicit universal boundary-response tables, even on cyclic graphs.
It does not force the graph description to be large or bound evaluation
at one fixed input. Value-dependent simplification, conditional layouts,
distributive rewrites, and implicit boundary functions remain outside.
In particular, do not infer that slicing a small control variable and
choosing a different representation per slice needs exponentially many
slices. No such conditional-model bound is proved.

The witnesses remain full-domain Catalan states with chi=eta=0 and
unproved erodibility. Their common first-event delay is k=O(n), and all
event-output fibre clocks are exactly 2k. This is not scalar-clock or
canonical counting hardness. A genuinely different encoding, an implicit
composition law, or a proved narrower domain can still change the problem.
More layout tuning of the same universal explicit operator is not a
promising next compiler experiment.

The new finite audit checks sixty bit orders/trees and dyadic controls,
219 physical signatures and 829 bit-spliced cross pairs, reusing the
digest-identified exhaustive marker-cut audit. Large matrix sizes are
proved, not enumerated. No shortcut for the saved long scalar wait was
obtained; its exact arithmetic computation remains the primary gap.

The [learning specification](../notes/returns/return-learning.md#next-target-invariants-that-support-conditional-arithmetic-coordinates)
puts the user's two suggestions together: learn candidate conserved
information from several trajectories, then seek conditional arithmetic
coordinates with a cheap jump law. Canonical-only invariant training is
uninformative about orbit separation, and one common nonzero abelian phase
increment on all C_n is already impossible by the coprime-cycle lemma.
Neither a supplied period nor an orbit-enumerated phase map qualifies as
a constructor. The bounded invariant fit above has now been executed;
it found no positive transformed update. Retain exact endpoint/clock
obligations for any next proposal on the saved expensive jobs.

The [histogram theorem](../../histogram-obstruction.md) rules out a broad
unordered embedding even on the canonical cycle: any exact autonomous
factor depending only on the occupancy multiset has latent period at
most two. The equal-histogram phases A R_n and A^-1 R_n also have scalar
inverse waits n and n-2. On all Catalan states, arbitrary histogram-only
invariants and autonomous factors collapse completely. That stronger
collapse is not proved on the erodible restriction. The full-domain
histogram graph has a subexponential alphabet, but its root closure
contains every histogram and its shortest root return is falsely two.

Static clock models cannot repair the problem merely by retaining a
fixed observed prefix. Erodible root-block pairs with an arbitrarily
long common prefix, identical histograms, terminal flags, and both root
colors have waits 1 and m-1; section targets have clocks 9 and 4. The
former gives an unbounded approximation-ratio obstruction for that
interface. These root-block pairs are not asserted canonical.

The actual longest saved width-50 target now has a sharper diagnostic:
an erodible alternative retains its first thirty cells, full histogram,
maximal trailing run six, and normalization deficit three, yet has clock
16 instead of 293552. Its membership in the canonical cycle was explicitly
tested and rejected using the previously verified full orbit. Do not
mistake this for a canonical-only retained-prefix collision. A bounded
search of the two smaller jobs found no deficit-preserving alternative
in the tested root-order family; five large-job alternatives reached
the 10000-step cap. These are controls for the stated feature interface,
not a general long-wait rule or an all-width counting lower bound.

Retain ordered information when proposing the next exact scalar rule.
More moments, richer unordered pooling, or a larger histogram-only
network cannot overcome these exact collisions. Position features,
histories, and implicit arithmetic composition remain open, with the
same requirement to demonstrate savings on long clocks and construction
cost. This turn found no positive rule bypassing the hard source wait.

The [binary-time theorem](../../binary-time-obstruction.md) closes a different
explicit-model route from unary-time transfer: reading only O(log t)
digits does not guarantee a small model. Exact finite or linear return
models need at least the odd part q of the canonical period in width.
This holds at one fixed input length, with position-dependent transitions,
using queries below 7p^2. It covers both natural digit orders, not arbitrary
bit permutations. The linear return bound holds over every field; for
prime q, a separate circulant argument gives the same head-output bound
in characteristic zero. Powers of two have small digit return machines,
so retain q rather than incorrectly replacing it by the full period.
No exponential growth of q is proved.

Single-lap cell diagrams are outside that theorem. Their bounded oracle
audit charges literal orbit generation, all diagram construction attempts,
and reachable nodes with sharing across cells. The larger sampled results
remain roughly orbit-sized in both natural digit orders, including clipped
occupancies. This provides no reason to build a larger compiler for that
representation. It is finite evidence, not an all-width lower bound.

For the user's ML/invariant/embedding directions, retain the scalar target:
learn or synthesize explicit arithmetic transformation rules that bypass
the expensive saved waits, with exact verification and work-weighted
evaluation. A rule language needs operations beyond integer +,-,* alone;
an invariant must constrain clocks or enable such a transformation, and
an embedding must make long-time composition cheaper to qualify. These
are criteria for a new candidate, not a claim that one has been found.

The [support-history theorem](../../support-history.md) makes the history
escape precise. For n>=3, 2n-4 consecutive zero/nonzero masks distinguish
all Catalan states. A new exact interval decoder reconstructs the state
in polynomial work, or supplies two compatible states when a shorter
history is ambiguous. The normalized width-50 long-wait inputs need
only 9,17,17 frames for uniqueness among all C_50; the shorter aliases
are independently replayed, without claiming they are erodible.

This also extends the ordinary branch-grammar obstruction to masks
alone: a full-lap mask grammar needs at least ceil(p/(2n-5))-1 binary
concatenations. Time-major bit serialization still needs p/poly(n)
size. Do not pursue an ordinary full-mask grammar as a way to change
the asymptotic classification of traversal. Conditional/arithmetic
generators, separate per-cell representations, and scalar counting
remain open. Knowing how to recover a state from observations does not
compute its future clock. The driven positive-boundary normalization
also agrees with I until the first terminal event, so literal
normalization does not remove the long-wait bottleneck.

The [scalar congruence theorem](../../scalar-clock-congruence.md) now gives a
direct erodible-domain obstruction for scalar clocks. At each n>=7,
same-parity section inputs with chi=eta=0 have opposite clock parities.
No integer-coefficient polynomial or circuit using only integer
constants, addition, subtraction, and multiplication can represent q,
regardless of size or degree. Odd-denominator rational expressions fail
too. This is not the earlier real-polynomial degree theorem and does
not exclude arbitrary rational coefficients, division by even numbers,
or piecewise formulas. Increasing integer arithmetic degree alone is
not a useful next experiment.

For interior waits, a root-concatenation pair defeats every fixed
occupancy residue modulus. A globally integer-valued polynomial formula
requires degree Omega(n), with the global integrality condition stated
explicitly. The same work proves q(R_2||R_2||1^L)=2L+7 for L>=3 as a
positive clock control. Its linear horizon does not bypass clock
conservation. The actual long canonical waits remain unsolved; candidate
learning or symbolic rules need a richer arithmetic language and should
be evaluated on those waits, not only on short root concatenations.

The [support-factor theorem](../../support-factor-obstruction.md) excludes a
broad nonlinear shortcut: an exact autonomous factor that sees only the
current zero/nonzero mask must be constant on E_n for n>=3, and on the
erodible joint-root-color domain for n>=5. Arbitrary support-only
invariants are constant at all relevant widths. Erodible completions
give controlled support paths to all ones, and two coprime constraints
collapse the resulting latent cycle. This needs no linearity, degree,
or dimension assumption. The controlled paths resample masses and do
not fast-forward the actual system.

Do not increase model capacity to seek an exact support-only autonomous
embedding on those domains. Retain occupancy values or history, use a
static clock predictor, or prove coverage by a narrower domain. The
theorem does not rule out those options or canonical counting. Learning
should still target the expensive saved scalar fibres below, with work
weighted by the clocks rather than the number of correctly predicted
queries; a one-step latent model alone does not provide a long-time rule.

The [whole-cell power theorem](../../physical-power-rank.md) closes the natural
physical-cell encoding escape for universal exact spatial linear power
tables. The inverse sweep has a radius-one flux formula on the original
occupancies. Separated holes move left while carrying 2/3 data entries
right; 2r holes transfer r independent bits across a fixed physical cut.
For n>=61 this gives rank at least 2^floor((n-24)/37), over every field,
with both known colors zero. A dyadic-power bound is 2^(n/74-2).
It does not prove erodibility of the witness family. Distinguish this
full-domain physical result from the erodible binary result below.

The [whole-cell first-event extension](../../physical-event-rank.md) similarly
gives rank at least 2^floor((n-32)/49) for n>=81. Every input has the
same supplied delay and, at sufficiently large widths, starts exactly
in the sixteen-zero section. All output fibre clocks nevertheless equal
2k. Thus changing the universal endpoint relation from binary bits to
whole cells does not avoid exponential explicit rank, while scalar clock
rules, nonlinear implicit updates, and a proved erodible-only restriction
remain possible. The transport intervals are only linear in width;
adding them as traversal leaves alone is subject to clock conservation.

The [inverse block counter](../../inverse-silence-counting.md) now supplies a
complete exact period-and-midpoint implementation using independent
balanced suffix cycles and recursive prefix-event queries. Its exact
ledger is `literal sweeps + reused cached clock = period + midpoint
replay`, with catalogue work additional. Without memoization, recursive
delegation only moves the same elapsed-time work to smaller widths.
Adding analytic leaves with only polynomial-length advances still gives
a p/poly(n) leaf-work lower bound. A long-time algebraic rule or a bound
on substantial cache reuse is needed for an asymptotic improvement.

The accompanying scalar fibre rule proves q=2L-2 for a trailing run of
L>=2 ones when its prefix remains inactive for the first L-1 inverse
steps; q=1 for a single trailing one. At width 50 it covers 71669 of
71672 section queries, but the remaining clocks 293552,1402,1402 consume
296356 of 439822 sweeps. Their full canonical targets are saved in
`results/inverse-silence-counting.json`. Evaluate learned rules on these
expensive exceptions separately from unweighted accuracy. A scalar rule
still needs endpoint recovery or a proved aggregate replacement to yield
the complete count. The tested inverse counter remains slower than the
scalar baseline, even with suffix caps through ten; do not pursue larger
catalogues alone as the missing asymptotic mechanism.
The largest scalar target is the exact endpoint of the earlier width-50
lazy wait: 205 inverse steps to its preceding section plus the saved
293347-step forward wait give the same 293552-step fibre. The remaining
bottleneck has not disappeared under the change of interface.

The [scalar clock follow-up](../../scalar-fibre-polynomial.md) proves that
q>=2L-2 always, and the inverse-prefix condition is necessary and
sufficient for equality. Use this exact test before learning the larger
clocks. After L-1 inverse sweeps, the timer is a deficient root with
mass L-r and the prefix has surplus r. The three width-50 exceptions
normalize to (L,r)=(6,3),(10,1),(10,1); their full normalized states and
remaining reference clocks are saved in `results/scalar-fibre-audit.json`.
This normalization removes only a linear amount of time; seek a rule
for the remaining long evolution, or a proved aggregate replacement.

Ordinary polynomial or everywhere-defined rational clock formulas on
all Catalan section targets need degree Omega(n), even inside the known
joint-color restriction. The affine proof includes nonerodible states;
do not extend it to E-only formulas or to arbitrary nonlinear features.
A separate erodible Boolean-cube scalar matrix has full rank at the
four saved sizes 2,4,8,16, but no all-width scalar rank bound is proved.
Further finite rank tables alone would not settle that question.

The [erodible event-rank theorem](../../erodible-event-rank.md) now excludes
uniform small exact matrix-product relations for first-event endpoints
in aligned binary coordinates. For 5r+9<=k<=8r+16 and n>=4r+2k+9,
rank is at least 2^r over every field, even when every cross input and
output is erodible with both known colors zero. Every input has first
event exactly at time k. At every n>=41 this gives rank at least
2^floor((n-27)/14). The new guard uses two root suffixes: a two-step
prefix delays the first root beyond its width, allowing the second root
to evolve as an independent event timer. Both append operations preserve c.

Do not pursue a subexponential explicit bond dimension for that universal
event relation. Direct scalar fibre counts, nonlinear endpoint evaluation,
a different encoding/order, or a narrower proved family covering actual
counter calls remain open. The theorem does not bound canonical counting
time, the scalar fibre function, or the number of canonical terminal runs.
Every target in the hard relation family has fibre size exactly 2k,
proved by a backward root-append identity. Use this as a separation
control when studying scalar clock rules: endpoint-relation complexity
alone is not evidence that its fibre cardinalities are hard. The same
identity submatrix rules out small nondeterministic one-way recognizers
of aligned input/output pairs, so ambiguous clock guessing does not
restore a compact universal event relation either.

The [endpoint-fibre clock reduction](../../event-fiber-counting.md) gives a new
counting target. For a terminal-one section state s with next endpoint y,
the clock is exactly the number of states whose next positive endpoint
is y. Endpoint fibres therefore recover the weights of the section
permutation. Starting at the all-one state, those weights determine the
canonical period and the physical midpoint bit without reconstructing
states inside the gaps. The supplied finite evaluator verifies complete
counts through width eleven, but enumerates all C_n to construct its
relation. It is not a faster counter.

The two-width refinement uses F_(n-1) to get an entire positive-run
length, then F_n to get the following zero-run length. It needs two
endpoint queries and two fibre counts per run pair. Lower-width inputs
are erodible but need not be canonical. This batches long positive runs,
but width 50 still has 71672 runs, requiring 143344 endpoint queries.

The reduction still identifies useful observables, but a compact exact
long-event relation would need to escape the representation class just
ruled out. Charge construction, endpoint extraction, fibre counting, and
the number of terminal runs for any replacement.
Correctness only on E x E is not enough when summing over all Catalan
inputs: the relevant erodible target columns must reject false nonerodible
preimages, and endpoint extraction must reject false outputs. The stronger
mixed-domain interface inherits the new rank obstruction. No
subexponential run count is proved. This route changes
the counter to section inputs; it does not assign whole-gap clocks to the
existing interior-phase lazy jobs.

The same work supplies an exact 56-state aligned relation for first
events of time one or two. It accepts the same inputs that require
exponentially many deterministic output states. Its fibre counts are
min(2,gap), so it cannot be extrapolated to a long clock. This positive
control demonstrates that the deterministic event-selector obstruction
does not itself imply an erodible event-relation rank bound. The new
long-event theorem establishes rank separately. Its spatial conclusion
remains specific to aligned binary coordinates on the erodible promise.
The new physical-cell rank theorem above has a broader Catalan domain;
its erodible-only extension is unproved. The deterministic bounds do extend to
whole-cell input/output because the two completion heads differ.

The [deletion-code counter](../../deletion-code-counting.md) now supplies an
exact driven-tail composition law and starts from C(U_n)=R^n without
constructing the canonical orbit. A separation theorem skips whole small
prefix cycles while subtracting the elapsed clock from later deletion
times; it also supplies the terminal bits needed at the physical midpoint.
The prefix catalogue can be polynomial by limiting its width to O(log n).

The [lazy evaluation experiment](../../lazy-deletion-counting.md) is now
implemented and audited. At width 50 it uses 114 stream nodes and 286
stream event coordinates, in addition to its charged controls and cycle
histories, but still takes 441312 auxiliary sweeps. Three first-deletion
waits consume 98.6% of those sweeps. Exact lookahead and caching ablations
do not remove this work. Laziness improves storage in these controls;
it does not provide the required long-time rule.

The [actual-job audit](../../lazy-deletion-counting.md#5-canonical-origin-does-not-imply-a-canonical-auxiliary-cycle)
also shows that canonical origin does not imply a same-width canonical
cycle: the dominant width-42 and width-48 jobs have complete periods
228794 and 540550, with maximum heads only 28 and 32. Their combined waits
are 141946 sweeps. Both are erodible and inside the sixteen-zero invariant
suspension. A same-width root-cycle model would omit them. Preserve
parent/driver provenance when collecting learning or symbolic-rule data,
and prove that any proposed restriction covers the actual auxiliary calls.

Driven queues satisfy Q_(y||z)=Q_z composed with Q_y for balanced Catalan
blocks. Dynamic unforced splitting reduces gate work, but expanding all
driven queues creates 533486 stream nodes at width 50. None of the larger
controls beats scalar runtime. Seek an algebraic simplification of these
cascades, or a proved first-deletion time-and-endpoint rule on the saved
long-wait states. Do not infer a fast counter from 32 outer actions, a
small number of requested events, or a concise one-step circuit. A
canonical width-eight insertion passes through a shielded nonerodible
queue, so internal state cannot be reduced to finite erasure codes alone.

The [first-deletion endpoint theorem](../../first-deletion-obstruction.md) now
extends the universal power-compilation barriers to one stopping event.
An inert guard and timer place any A_m^k x inside an event endpoint at
exactly time k, adding only 2k+4 cells. Universal deterministic endpoint
transducers and spatial linear relations consequently require exponential
explicit size in the width. The clock is already supplied on these
witnesses. This does not rule out a nonlinear implicit evaluator,
time-only computation, or a solver specialized to erodible/canonical jobs.
The existing guards already have chi=eta=0 for k>=2 and start exactly
in the certified sixteen-zero section for k>=15. Those promises do not
remove the exponential representation bounds.
In particular, some guarded inputs have a shielded core, so do not apply
this bound to the saved canonical-derived waits without a further proof.

The [erodible event-selection theorem](../../erodible-event-obstruction.md) now
settles the unparameterized deterministic endpoint-table question inside
c=chi=eta=0. At width n>=12 the state bound is 2^floor((n-10)/2), using
two fixed erodible completions with first-deletion times one and two.
Their endpoint heads always differ, so any output emitted before reading
the completion contains only ones. Equal machine states would force equal
complete endpoints, contradicting an explicit injective parent family.
This handles arbitrary output delays without the earlier guard's
shielded-core problem.

The clock interface is essential. Supplying the time first allows a
constant-size transducer on these short-event witnesses, and storing the
input in linear memory gives inexpensive evaluation. This is not a
long-wait computation-time lower bound. Neither short-event statement
alone gives a known-clock erodible rank bound. The new two-root timer
construction supplies that bound for spatial linear relations at longer
clocks; it does not infer it from the deterministic selector argument.

The [erodible spatial-rank theorem](../../erodible-power-rank.md) proves rank
at least 2^r across an aligned binary cut for 5r+9<=k<=8r+16 and
n>=4r+8+k, over every field, even
when both inputs and outputs satisfy c=chi=eta=0. Appending a root block
preserves c: A^-j(x||R_k)=B^j(x)||R_(k-j), where B(x)=A^-1(x||1).
This gives a common erodible completion that makes every powered output
have the same binary prefix. All cross-spliced outputs are therefore
genuine erodible images, producing an identity submatrix. At a dyadic
power linear in n the rank is at least 2^(n/20-3). Exact small spatial
linear power tables are now excluded on this domain too. Nonlinear
implicit evaluation and further proved actual-job restrictions remain
open; the result does not give a faster first-deletion clock or endpoint.

The [combined-filter extension](../../filtered-power-rank.md) strengthens this
power-table result to E intersect I_16, with both root colors, using a
constant-size section seed and reverse-erasure coding. Its all-width
bound is 2^floor((n-1385)/9) at a linear power, and its dyadic bound is
2^(n/20-185) for n>=2048. The seed's finite erasure certificate and every
cross-pair promise are checked independently. This rules out the
remaining fixed-section repair for those universal exact tables, not
canonical-only jobs, scalar counting, or other encodings.

Retire all-r injectivity of the earlier long-wait normalized pairs as a
primary target: it would repeat the unparameterized selector obstruction
now proved by the simpler construction. Reopen that family only if it
yields a genuinely stronger clock promise or a useful implicit update.
The counting target remains a clock-and-endpoint rule on the actual
auxiliary jobs, with their full state and parent/driver provenance.

The [terminal-observation experiment](../../terminal-observation.md) also shows
why erodibility alone is not a sufficient state summary. A conjectured
injective terminal-history factor passes through width eleven but fails
at twelve: two erodible cycles have identical infinite terminal words
and different first-deletion endpoints. A period-146 erodible cycle has
terminal period 73. Even a 19-sweep erasure time need not bound the
observation horizon: a saved pair agrees for 701 initial terminal bits.
These are exact finite certificates, not asymptotic growth claims.
The [root-restriction follow-up](../../root-terminal-observation.md) closes the
joint-color escape at width fourteen: erodible period-40 cycles share
their entire terminal history but have different deletion endpoints and
erasure times. Aliases also occur inside the sixteen-zero invariant
suspension at width 25. At width 27 an erodible input exactly on the section
has full period 468 and terminal period 234. No alias involving a canonical
root cycle or two simultaneously section-aligned inputs occurs in the
audited ranges; these are finite negative findings only. No two different
full periods share a history in these controls, so an arbitrary scalar
period decoder is not refuted. Retain a proved sufficient state description
on the actual jobs; the combined known invariant restrictions do not make
terminal history sufficient on their larger domain.

The [erodible head-observation certificates](../../head-observation-obstruction.md#8-erodibility-does-not-restore-clock-period-or-midpoint-decoding)
now close the corresponding head-only escape more strongly. At width 20,
two erodible inputs exactly on the sixteen-zero section have identical
infinite histories in their first sixteen cells and equal H=468, but
first-deletion clocks 19 and 1 and full periods 936 and 468. Their entire
section-indicator streams also agree. Another pair has the same observed
history, H=467 and full period 1872, but different physical midpoint bits.
These are exact finite information obstructions, not an asymptotic
hardness result. Neither cycle is canonical. Keep these pairs as checks
for learned or symbolic summaries; full-state and actual-provenance rules
remain the useful next target. In particular, the larger root-compatible
domain does not admit a head-only decoder even with erasure time supplied.

The user suggests looking for additional invariants and embedding states
in a structure with simpler dynamics. Both remain viable research themes.
Look for a conserved quantity whose level sets aid counting, or coordinates
in which long-time updates compose cheaply. Charge the constructor and
coordinate conversion; an easier supplied representation is insufficient.

The [eroding-prefix invariant](../../eroding-prefix-invariant.md) is now a
genuine new global invariant. Sweep and delete a terminal one; the eventual
surviving width is preserved by the original sweep, by a balanced-prefix
coupling and finite-permutation argument. Every canonical phase erodes
completely. Its zero fiber further reduces the old joint root colors,
and its pullback to F_(31,435) retains 3997 of 4862 states at residual
width nine. This is more information than the preceding cubic search.

Reflection does not produce a second core invariant: the transported
cut theorem now proves `c(Kx)=c(x)` at every width. The reflected
first-deletion time is exactly the backward wait to a terminal-one state.
Intersecting the two zero fibers adds no information, and reversal alone
does not calculate a long terminal-free gap.

The root erasure time H(R_n) satisfies H(R_n)<=p_n, and H(R_n)-n+1 is
nondecreasing. No exponential growth theorem follows from the finite
samples. A compact representation of erasure/deletion-time data is worth
investigating, but the current classifier enumerates trajectories. Also,
an explicit two-branch construction gives at least 2^floor((n-4)/2)
erodible states inside chi=eta=0. Do not turn this invariant into another
whole-domain enumeration counter. Seek a constructive symbolic rule,
additional root-specific information, or a useful asymptotic bound.

The [ordered-product theorem](../../ordered-product-invariants.md) now covers
arbitrary groups, extending the preceding abelian result. A full conserved
product on the prefix-sum graph or minimal root-color graph is constant
for n>=5, even with noncommuting matrices of unbounded dimension. The
finite bases have replayable noncommutative word-elimination certificates;
the proof does not infer group triviality from abelianization. Changing
matrix dimension or commutativity cannot rescue exact full-product invariance.

Spectral invariants remain viable outside the newly excluded uniform
power-word language. The [all-dimension theorem](../../uniform-spectral-obstruction.md)
shows that for fixed invertible U,V over any field, every conserved
polynomial class function of `U^(x_1)V ... U^(x_n)V` is constant at each
width, provided invariance holds on all Catalan states at all widths.
Root-prefix padding extracts a commutator; invertible recurrences extend
its readout invariance to a normal subgroup, and conjugacy invariance
then removes the full commutator subgroup. The finite-group version
covers arbitrary class functions. Do not retry this all-input invariant
language merely with larger fixed matrices or a spectral parameter.

The [canonical-only follow-up](../../canonical-spectral-obstruction.md) closes
that escape for unitary/orthogonal trace and full-spectrum models. Fixed
unitary factors preserving trace on the first root step at widths
2,...,d^2 must commute, so their entire product loses all state information.
Hermitian factors, even singular ones, need only width two. A learned
model passing a few widths is not enough: exact orthogonal controls first
fail as late as width eight. Under a uniform approximate trace-invariance
assumption at all widths, a norm bound also limits trace variation; finite
training error alone does not establish that hypothesis.

For general invertible factors, the canonical first-edge spectrum tests
through `binom(d,floor(d/2))^2` force a unipotent commutator. Nonidentity
unipotent commutators remain possible, and this condition is not sufficient
for invariance. A uniform nonunitary spectral proposal must address this
remaining case. Arbitrary polynomial readouts are outside this canonical
extension. Do not spend another model search on conserved unitary traces
without changing the local-factor language or width dependence.

General nonunitary canonical-only invariance, width-dependent factors,
non-Hermitian singular factors, and more general M(a) remain outside
these results. The earlier
[matrix controls](../../spectral-matrix-embeddings.md) exclude even singular 2x2
power-word factors, while an explicit position-dependent 12x12 construction
encodes the known color in its characteristic polynomial. Spectrum
preservation does not imply conjugacy, as an exact rank witness shows.

Sweeps plus cyclic rotations at balanced cuts connect the full domain
through width twelve in a separate finite audit. An all-width connectivity
proof would exclude every cyclic invariant, a stronger statement than
the power-word theorem. No such proof is established; the matrix theorem
does not rely on extrapolating that graph observation.

The [cubic discovery experiment](../../cubic-boolean-invariants.md) recovers a
second four-cell invariant eta with a uniform category proof. A 24x24
spectral product records both bits. Their common root level set is exactly
K_n, the old three-coordinate tower union of size C_(n-2)+4 C_(n-3), so
this is a recovery control, not another reduction. Exact ranks at n=7--11
exhaust all F_2 degree-at-most-three one-cell-indicator invariants and find
only functions of those bits. No all-length exhaustion theorem is claimed.

The [return-map audit](../notes/returns/return-cubic-invariants.md) now applies this feature
search to F_(31,435), after removing the known 16-cell template. At residual
widths 10 and 11 only constant functions survive; at widths 8 and 9 the
extra functions are two singleton fixed-point indicators. This is finite
exhaustion over F_2 and does not exclude other invariant languages.
Seek additional information inside the canonical component or a more
composable weighted return law, using a structural reason to choose new features.
Any candidate must justify its endpoint and clock, with construction and
midpoint access charged. Do not enlarge the original-domain model merely
to recover earlier stages of the existing tower hierarchy again.

The [binary embedding theorem](../../binary-sweep-transducer.md) now gives an
exact four-state sweep and a uniform obstruction to explicitly compiling
its powers. Every deterministic subsequential transducer for A_n^k on
all promised Catalan inputs needs at least 2^k states when n>=7k+2, even
with arbitrary emission delay and terminal outputs. The proof constructs
2^k distinguishable equal-length prefixes with two common valid completions;
it does not infer exponential growth from finite minimized-machine counts.

The [erodible-domain extension](../../erodible-power-obstruction.md) now proves
at least 2^r states for 5r+9<=k<=8r+16 and n>=4r+10, with all inputs
satisfying c=chi=eta=0. Taking the largest power of two k<=n gives a bound
of at least 2^(n/10-3). This applies at an actual repeated-squaring stage.
The witnesses have polynomial constructors and two common erodible
completions. Their encoded prefixes have linear erasure time, but no such
bound is claimed for the completed inputs. The separate event-selection
theorem above covers the unparameterized erodible first-event map.
The [event-rank theorem](../../erodible-event-rank.md) now covers exact spatial
linear relations on known-clock erodible events. The
[spatial fixed-power extension](../../erodible-power-rank.md) now uses a common
root completion and proves an exponential identity-submatrix bound with
every input and output still erodible.

Stop trying to flatten the binary cascade into a small universal state
table: repeated squaring already hits exponential size at k=Theta(n).
The implicit k-layer cascade is small, and its direct evaluation at these
times is polynomial. A surviving composition proposal must exploit that
implicit form algebraically, change coordinates, or specialize to a proved
smaller domain covering the actual jobs. Erodibility and the known colors
alone do not suffice for small deterministic or spatial linear power
tables. These theorems do not bound canonical periods or exclude
aggregate-only counting. A constant-size one-step machine alone
does not provide the long-time mechanism the objective requires.

The [spatial-rank theorem](../../binary-power-rank.md) also blocks replacing that
table with an exact low-dimensional linear transfer along the binary word.
For n>=8k+2, a central-binomial identity submatrix lies entirely within
valid Catalan input/output pairs. Every separated linear representation
at the indicated cut, including position-dependent matrix-product
operators and weighted automata over any field, has dimension at least
binomial(k,floor(k/2)). Thus exact low-bond universal power operators also
become exponential during repeated squaring. Investigate nonlinear
implicit composition or canonical/aggregate restrictions; scalar
precision and signed linear combinations do not avoid this rank bound.

The [ordered-sequence ML pilot](../notes/returns/return-learning.md#sequence-pilot-ordered-inputs-did-not-yield-a-usable-mechanism)
is now executed. Three frozen GRU runs give 55.67% ensemble accuracy and
0.5827 mean-width AUC at widths 81--88; the matched tree baseline gives
55.78% and 0.5757. Exact subtree swaps change the return event in 16 of 91
pairs, but the GRU score moves correctly in only six. No composable return
rule emerges. Simple boundary-only ablations explain some, but not all,
of the finite predictive signal. The limited training budget and low GRU
training accuracy do not establish an architectural impossibility.

Use ML to suggest explicit invariant or transformation hypotheses, then
verify them independently. Approximate prediction can help discovery;
exactness is required when a conjecture becomes a counting component.
This direction does not depend on ETH or #ETH. Widths 81--88 have now been
used and cannot serve as untouched tests for an adapted model.

## Latest theorem: a new clock primitive or input-dependent control is necessary

The [total-clock theorem](../notes/returns/return-clock-lattice.md) excludes the entire
straight-line weighted A/P/E language for the next five- and
seventeen-zero all-input returns. Summing a signed clock over C_m is a
homomorphism, and every generated program has total in
gcd(C_m,C_(m+1)-C_m) Z. At m=4 this is 14 Z, but literal physical
return totals are 494 and 15447. Every endpoint and time is independently
checked against the certified arithmetic-family evaluator.

This permits arbitrary word length, negative exponents, nested powers,
and shared composition circuits. It remains true under arbitrary weighted
coordinate conjugacy, time-origin potentials, and additional zero-clock
permutations. In the last enriched language the total-clock condition is
also sufficient; endpoint freedom cannot repair the failed congruences.
Even arbitrary integer-coefficient polynomial head clocks retain an even
total at m=4, so they cannot represent the seventeen-zero return either.

Stop searching for a universally correct next return by merely adding
signed A/P/E blocks with their natural clocks. A surviving constructor
must justify a new elapsed-time primitive, use state-dependent control,
change the section, or prove a canonical-only restriction. An independent
clock expression is a substantive new obligation, not a cost-free label
to attach to an endpoint program.

The audit checks R=1,...,20 at m=4. The known 1/2/3/4/8/16 seeds pass;
R=7 also passes the necessary congruence and is not thereby certified.
The witnesses use every reduced section input, not just the prescribed
root orbit. Thus they do not establish a canonical counting lower bound,
an exponential period bound, or impossibility for other sections.
The original subexponential counting goal remains open.

## Previous: exact linear latent counting has a rank obstruction

The new [approximate-clock result](../../approximate-linear-counting.md) extends
the obstruction to models with accumulated absolute false weight B:
d >= p_n |c|/(|c|+B), where c is the predicted root amplitude. Small
pointwise test error is insufficient; charge its accumulated weight
over the relevant time interval. If d and B/|c| are subexponential,
direct simulation is already subexponential. Fixed-degree polynomial
readouts inherit the corresponding monomial-dimension bound.

Do not extend this conclusion to every approximate cumulative readout.
Given p, a sparse random Fourier model of polylogarithmic real dimension
approximates ceil(t/p) within 1/2 simultaneously for every integer time
with high probability. Rounding gives exact counts despite large
absolute errors in the differentiated root detector. The numerical
period-2048 control uses 465 real coordinates and passes every residue;
it is explicitly not a certified floating-point counter. All these
coefficients are constructed from p itself. A future learned-clock
proposal must construct its coefficients from n without supplying the
period, and must recover terminal-section parity as well. The remaining
bottleneck is construction, not a blanket rank barrier for rounded models.
One sufficient target is uniform absolute error below 1/2 for cumulative
root and terminal visits through C_n+1, with fast random-time evaluation.
Binary search then locates the second root visit in O(n) evaluations,
and a rounded terminal count at p_n yields its parity. This remains a
conditional interface; neither training error nor a supplied-period
Fourier control establishes its constructor or uniform error guarantee.

The [monotonicity theorem](../../monotone-rounded-clock-obstruction.md) qualifies
this target: a raw monotone linear cumulative predictor with error <=1/4
needs dimension at least p_n/3; error <1/6 needs p_n. More generally,
D(1+2 epsilon+2 V_minus)>=p_n(1-2 epsilon), so subexponential dimension,
downward variation, and inverse rounding margin imply that direct
simulation is already subexponential. Fixed-degree polynomial readouts
inherit the corresponding monomial bound. The known joint root-color
domain ensures that the required two-period interval fits the Catalan
horizon for n>=4.

Do not enforce raw monotonicity or a small total-variation penalty as a
free repair of the sparse Fourier escape. The numerical running-maximum
repair preserves the error but has a certified necessary feature count
of 814, exceeding the original 465-coordinate numerical model. The
repair is nonlinear. A shrinking-margin geometric first-hit CDF remains
a positive control, with exact rational cutoff checks through p=2048;
it uses a supplied period and does not count repeated root returns.
Any successor still needs a constructor from n and terminal parity.

The [positive recurrent construction](../../positive-rounded-counter.md) now
realizes that shrinking-margin escape beyond a first-hit CDF. With p
supplied, a logarithmic number of geometric activation phases followed
by positive rewards produces a raw monotone count starting at zero and
rounding to floor(t/p) for every integer t. A proved tail bound supplies
margin at least 1/(4p); a certified dyadic truncated-polynomial evaluator
has polynomial bit cost in log p+log t, avoiding exact denominators of
linear-in-t bit length. The audit covers 107 exact intervals and times
with up to 4097 bits.

Do not seek a representation-only impossibility from positivity, exact
initialization, recurrence, monotonicity, and rational coefficient size
with no lower bound on the rounding margin. This construction satisfies
all of them. Its reward probability is 1/p, so the parameter construction
already encodes the answer. The research target remains deriving rates
or other counter parameters from the physical rule and n, with total
construction cost and terminal-section parity accounted for.
Every integer period sequence below 4^n has polynomial-size clocks of
this form nonuniformly. Do not interpret a successful fit to supplied
periods as evidence that those periods are easy to compute.

The [linear-model theorem](../../linear-orbit-obstruction.md) works on the
canonical root cycle itself. A model z_(t+1)=M z_t with a linear root
marker needs at least p_n features, over any field. With affine dynamics
on d variables and a polynomial marker of degree D, it needs
binom(d+D,D)>=p_n. The same applies to polynomial cumulative-root counts.
For fixed D, a subexponential explicit dimension therefore implies that
direct simulation was already subexponential. This excludes an asymptotic
shortcut within that class without assuming exponential root periods.

Weaker outputs have useful separate bounds. Exact linear reconstruction
of the head requires rational cyclotomic modes whose orders have lcm p_n,
even if the model coefficients are arbitrary real or complex numbers.
At O(n) feature dimension this forces log p_n=O(sqrt(n log n)), so direct
simulation would again be subexponential. Binary linear state dynamics,
even with an unrestricted nonlinear decoder, needs at least 201660 bits
at the independently replayed width 35, because p_35=201661 is prime
and ord_(201661)(2)=201660.

An exact residue-energy audit checks widths 1--40 and 50. The head's
cyclic rank is p_n in 40 cases, but is 7518 at width 28 and period 7520.
Thus full head rank at every width is false; do not promote the initial
small-width pattern to a theorem. The rank certificates require the
enumerated head sequences, whose construction and scan work is charged.

For ML, prioritize nonlinear transformation/composition rules with exact
clocks and a controlled constructor. Approximate linear predictors may
still guide conjectures, and growing-degree decoders or genuinely
implicit models are outside the main rank theorem. Do not try to obtain
an exact fast counter just by increasing a small fixed-degree linear
latent model's training data. The main counting objective remains open.

## Previous: change the rule language before scaling program learning

The [positive-word ceiling](../../boundary-depth-ceiling.md) proves that no
positive A/P/E word containing E admits more than three successive
inductions under the current primitive rules. The bound allows arbitrary
word length, arbitrary positive A/P powers, and optional leading-tail
conjugacy at each level. The obstruction is an unavoidable interior
ordinary power; a longer positive source word does not avoid it.
An explicit complete residual table still has at least C_(m-3) entries
for an m-dimensional source. This excludes that compiler-plus-table
method, not all positive formulas or every exact counting algorithm.

The symbolic audit checks all 28,501 positive words through unit length
nine, with and without conjugacy. Signed examples reach depths four and
five. Existing lifts L^k(A) reach arbitrary depth with every source-step
factor equal to one, retaining the original smaller A problem. Both are
controls for a learning objective: positivity is a real restriction, and
depth alone can reward padding instead of progress on a fixed instance.

The next ML experiment should rank proposed **new transformation rules**
that act on a certified canonical return, particularly rules that pass
through the tower interior. Require an explicit domain, endpoint, clock,
and evaluator; first screen finite instances, then seek a uniform proof.
Keep midpoint access as a separate obligation. Compare total construction
and evaluation costs on the same original width, including any table or
search used to obtain a candidate. Neither a low prediction error nor
an increased induction depth is the success criterion.

Use the known 2/3/4/8/16-coordinate reductions as recovery controls and
the lift family as a padding control. Reserve untouched widths only after
fixing the candidate rule; the earlier ML test widths are already used.
Another positive-word enumeration with these same rules is exhausted as
an asymptotic direction. Signed identities, whole-word rules, and other
coordinates remain open, and the main counting objective remains open.

## Previous: the root action can be tiny while its coordinates remain expensive

The [canonical tower restriction](../../canonical-tower-restriction.md) proves
that the preceding full-domain interval obstruction disappears on the
root cycle. An explicit invariant union contains at most one selected
outer column in every parent tower group. It follows that an ordering
from the same nested-tower family represents the **restricted, consecutively
renumbered root orbit** with two interval pieces, for every n>=4.

This is an existence theorem, not an efficient coordinate constructor.
The implementation constructs the order by traversing its parent return
cycle, stores Omega(p_n/n) parent states, and performs exactly p_n-1
lower-dimensional sweeps. It supplies the correct period and physical
midpoint, but gives no asymptotic speedup. The invariant union is a
repackaging of the known three-coordinate return and still has size
C_(n-2)+4C_(n-3), asymptotic to C_n/8.

The audit checks complete counts at widths 4--31,35,50 against an
independent streaming counter. At width 50 the action has two pieces,
while its constructor stores 104,832 parents and evaluates 19,969,686
local gates. Charge the coordinate map as part of the algorithm.

Do not try to turn the full-domain tower theorem into an ordering-size
lower bound on this root restriction: there is now an all-width
counterexample. If pursuing root-specific interval counting, the relevant
target is an actual membership/ranking constructor with controlled work,
or a counter that avoids constructing those coordinates. Small final
action size is already available. This does not make full rank/unrank a
necessary task for every possible counting algorithm, and the main
subexponential objective remains open.

## Previous: no local tower ordering makes interval counting small

The [tower interval theorem](../../tower-interval-obstruction.md) excludes a
whole class of possible interval-orbit representations. Group states into
two levels of the exact sweep tower, allowing **arbitrary** base ordering
and independent arbitrary phase permutations in every column at both
levels. Every such order needs at least L_n+1 interval-isometry pieces,
where L_n=C_(n-1)-4C_(n-2)+3C_(n-3) and L_n/C_n tends to 3/64.
Direct affine charts with arbitrary slopes also need Omega(C_n) pieces.

The proof uses whole-column images: many interior columns send their top
outside their entire parent group, independently of the ordering choices.
It does not assume exponential canonical periods. A composition lemma
also forces any factorization into k interval-isometry permutations to
use at least L_n+k pieces in total. Thus more factors or an optimized
local ordering do not produce a small explicit interval input.

The natural tower rank/unrank is polynomial-time; the failure is in the
action's representation. The finite audit checks 49 complete orders and
165,935 domain states. Random orders audit the code; the theorem covers
all allowed permutations, including optimal ones.

Stop trying to rescue this route by reordering tower phases, selecting
better base orders, or splitting the sweep into more interval-isometry
factors. A successor must use arithmetic identities across different
columns, a noncontiguous representation with a proved evaluator, or a
canonical restriction. The existing boundary compiler still lacks
controlled interior powers and midpoint closure. This new full-domain
representation obstruction is not a lower bound on the original count,
and does not close the main research goal.

## Previous: exact boundary induction exposes the next closure obligation

The [boundary-word compiler](../../boundary-word-induction.md) now constructs
dimension-reduced programs from uniform identities, preserving endpoints
and signed clocks without supplied trajectory labels. Starting from the
proved one-zero physical return, it derives the two-, three-, and
four-coordinate reductions. It stops at an ordinary A^5 power that enters
the interior of the sweep tower. The larger certified seeds do not remove
this issue: F_(31,435) still contains an unsupported ordinary power.

The implementation counts a residual weighted permutation and recovers
the physical midpoint where the necessary access compilations succeed.
Table construction and binary powers are charged, and unsupported rules
and exponential residual tables produce explicit incomplete results.
An audit of 1,364 signed words finds 386 exact cycle reductions; four of
the 68 positive, even-clock cases still lack midpoint access. Count and
access closure must be checked separately.

A uniform lift embeds the original smaller sweep, its root period, and
its midpoint in a five-instruction P/E boundary program. Thus a short
word or two-mode boundary controller can still contain the original
counting problem. This is an exact reduction, not a hardness assumption
or an exponential-period claim.

The next target is **controlled induction through tower-interior powers**.
The tower D((a,z),t)=(a+1-t,J^t(0,z)) identifies precisely what the current
boundary rules omit. A useful extension must reduce the certified
canonical programs to o(n) residual width with subexponential total
program construction and midpoint-access work. Another finite seed or a
compact top-level expression does not supply that bound.

For ML-guided synthesis, rank verified composition rules by reduction
depth, total generated size, and access closure; retain both state and
clock verification. Use the known reductions as positive controls and
the root-preserving lift as a control against superficial compression.
No subexponential original counter or general impossibility proof has
been obtained.

## Previous: short arithmetic words need a richer recursive construction

The [exact program search](../notes/returns/return-program-search.md) supplies a new
unconditional grammar obstruction on the actual canonical orbit. At
physical width 30, no program with at most one exchange (forward or
inverse) and at most three arbitrary integer powers of ordinary/tail
sweeps reaches the normalized next 17-zero return. Exponents may be
arbitrary input-dependent functions, and the operation order may vary.
There is no restriction on the physical clock in this obstruction.

A four-power witness reaches the endpoint and uses fewer gates to execute
than the reference step. Finding it by orbit enumeration costs much more
than the reference, and supplies neither a general constructor nor its
physical weight. At width 29 a three-block endpoint program similarly
has a head-plus-exponent sum of 20 but a physical duration of 479.
The physical clock must therefore be retained independently of execution
length in a general search language.

An exact signature learner also rejects 4,784,350,561 fixed parameter
assignments in one four-power topology against all 39 canonical returns
at widths 18--29. That result covers only its explicitly listed finite
library; it is not an all-parameter obstruction. The known reductions
through 16 removed coordinates remain verified positive controls.

Continue only with a **recursive constructor** for richer, independently
weighted programs: allow additional exchanges or power blocks, then test
whether the program and weight can be produced from the input and remain
controlled under further induction. Charge any orbit-table construction
or supplied endpoint used during discovery. Do not promote isolated short
words, fitted parameters, or another finite obstruction into a counting
algorithm. There is still no growing-width program-depth bound, canonical
exponential period bound, or subexponential counter.

## Previous: use learning to discover exact transformations

The user proposed machine learning as a source of intuition. The first
[controlled experiments](../notes/returns/return-learning.md) are now complete. They use
exact F_(31,435) return transitions, whole-width train/validation/test
splits, and additional untouched widths 73--80. State summaries, fixed
prefixes, relative positions, and ordered local motifs have not produced
a useful exact duration rule or a closed sufficient statistic.

On 40,799 completed excursions at the fresh widths, the selected binary
return-event model scores 57.52% against a 50.72% majority baseline.
Relative features and local motifs score about 53%. Almost perfect
training fits do not transfer. Capped laps are explicitly labeled, and
no unobserved last-to-root return is manufactured. The finite prediction
failure is not an impossibility result for ML or counting.

The next learning effort should propose or rank **exact transformation
and composition rules**, with full-state verification and honest operation
counts. Recover the known 2/3/4/8/16-coordinate reductions as positive
controls. Score any new candidate on its ability to support further
dimension reduction or controlled long-time composition. Do not count
an unevaluated A^t oracle, supplied period, or orbit-enumerated lookup as
a fast constructor. Reserve new widths for confirmation after discovery.

The first-contact feature deserves mathematical attention only if it
leads to such a rule: the existing canonical width-23 witness already has
the same complete first prime factor but different return durations.
Neither its importance score nor another small feature catalogue closes
the dynamics. Avoid spending the next round merely increasing predictor
capacity or proving another obstruction to the same summaries.

The original subexponential counting objective remains open. The
canonical composition and period-growth questions below still apply;
the conditional generic-complexity argument is not the basis for choosing
the next learning experiment.

## Previous: prove canonical correlation bounds before building a compiler

The [correlated-counting reduction](../../correlated-fibre-counting.md) closes a
gap left by the compact product representation. For r control bits, a
family of fixed physical completions at N=2r+2 realizes every word during
r genuine sweeps. Supplying pairwise prohibitions on simultaneous holds
makes their exact aggregate count equal to independent-set counting on
the graph of prohibited pairs. Under #ETH, no deterministic exp(o(N))
uniform solver exists, even with O(N) factors and bounded occurrences.
This uses an external complexity theorem with a proved linear-width
physical reduction; it is conditional, not an unconditional lower bound.

The graph of exclusions is supplied externally. It has not been derived
from canonical return or midpoint constraints, so the result is not a
hardness theorem for the original pulse count. The all-release canonical
checkpoint is always an accepting witness, but counting all accepted
completions remains hard under the assumption. The result rejects a generic
nonlinear compiler justified only by sparse, constant-size factors.

The implemented counter succeeds when a supplied variable order has
frontier width w: it takes 2^O(w) poly(N) bit operations, including its
construction. Paths have w=1; square grids give w=O(sqrt(N)). A long-range
matching has an exponential chronological table but a constant-size table
after reordering, so one poor elimination order proves no general hardness.
No good order, special factor algebra, or temporal compression has yet
been proved for the actual canonical counting constraints.

The earlier [fibre-readout theorem](../../fibre-readout-obstruction.md) requires
linear hidden information for uniform prediction, even with the entire
observed history. The [compatibility-rank theorem](../../fibre-compatibility-rank.md)
requires 2^r separated linear features, allowing arbitrary basis functions,
scalar precision, and signed weights. Bounded-degree decoding obeys
binomial(d+D,D)>=2^r. These unconditional representation bounds coexist
with a compact product decoder and cheap counts for independent prescribed
bits. Correlations, rather than factor size alone, are the new issue.

**Keep the counting objective centered on these remaining possibilities:**

1. **Canonical constraints with controlled composition.** Derive the
   actual constraints for a weighted first return and midpoint, then bound
   their interaction and intermediate descriptions without orbit replay.
   The new ingredient must be a canonical restriction or compositional
   identity that avoids the arbitrary-correlation barrier. A small final
   formula or a few finite return sections does not provide that mechanism.
2. **Canonical period growth.** A proved subexponential upper bound on
   p_N would make direct simulation sufficient. An exponential lower bound
   would strengthen existing period-relative obstructions. Neither is
   established. Do not infer either from finite growth fits or the generic
   fibre constructions, whose witnesses all have the same readout duration.

Stop trying to repair the memoryless compiler using observed history
alone, sublinear hidden profiles, a small separated linear basis, or a
full explicit alphabet. Do not assume that arbitrary sparse nonlinear
constraints can be eliminated cheaply. The first reset of a packed
positive composition reduces to the already studied one-zero section;
that recoding provides no new long-time closure.

A separate finite canonical probe also rejects a proposed one-or-two-base-
cycles shortcut: projecting the width-14 root lap to mass 12 visits six
distinct smaller cycles, of lengths 32,34,64,64,95,127. The audit replays
198 physical sweeps and 416 smaller-cycle sweeps. Apparent stabilization
in still smaller projections does not prove an all-width reduction or
period bound. The original subexponential counting goal remains open.

## Previous: retain ECO history or use an implicit interface

**New asymptotic obstruction:** the
[mass-prefix/ECO quotient](../../mass-prefix-obstruction.md) has exactly the
successors A_m and P_m (the latter stops before the last occupied cell).
Each edge has an explicit larger Catalan completion. Nevertheless, allowing
a new completion at every step reaches all 2^(m-2) positive compositions
after m-1 steps from the projected root. The same branching survives an
exact-root prelude and retaining the exact physical head and time.

Thus an explicit root-closed catalogue for a balanced mass-prefix interface
requires exp(Omega(N)) entries, independently of canonical period growth.
This rules out the attempted memoryless ECO compiler, including reachability
pruning within that quotient. It does not rule out implicit set operations
or a history-sensitive interface that enforces compatibility of deleted
fibres across time. It also does not prove exponentially many distinct
base cycles. The small finite canonical projection census must not be
promoted into an all-width cycle bound.

The next positive proposal must specify how it retains that compatibility
and prove a bound on its intermediate descriptions. Merely enumerating the
two locally exact alternatives is now excluded as a balanced explicit
construction. The original counting objective remains open.

## Previous: controllers must change the duration rule

The [controller theorem](../notes/returns/return-controller-bounds.md) sharpens the proposed
escape from the period-signature obstruction. For arbitrary permutations
of C_m times K modes, all sharing duration head+c_R, consecutive periods
P,Q force P=b*d and Q=s*(d+1)+z*d with b,s<=K and z<=K. This gives a sharp
integer optimizer. If Q is a multiple of P then K^2>=P; if P is prime and
2<=Q<=P, the exact relaxed minimum is K=P. The canonical removed widths
17 and 34 already need 26 and 201,661 modes, respectively. These are exact
finite consequences of independently verified periods, not an assertion
of infinitely many prime decreases or exponential canonical growth.

Two mode-dependent constants can fit any supplied pair of periods, so
the common-constant assumption cannot be silently dropped from the bound.
This fitting construction contains the supplied answers and is not a
counter. A direct two-mode section U_0={(a+1,0,z)}, U_1={(1,x)} was then
tested against F_(31,435). At physical width 23 it leaves the union after
two family steps. Its induced returns have mode-one, head-one durations
935 and 467 on the same canonical lap. Therefore even an arbitrary
w(mode,head,m) cannot describe that induced section.

The surviving target requires a duration rule that uses the suffix state
and a proved complete suffix successor, with a bound on construction and
evaluation cost. Extra phase labels alone are not a demonstrated closure
mechanism. Stop the particular two-section/head-duration proposal above;
other encodings and larger-domain restrictions remain open. Do not count
the new finite bounds as completion of the subexponential counting goal.

## Previous: constant head period can retain the entire counting problem

**New canonical restriction:** the
[period-signature theorem](../notes/returns/return-period-signatures.md) rules out more than
another endpoint formula. Any permutation of C_m with step duration
head+c_R, valid uniformly down to m=1, forces
p_(R+2) in {p_(R+1)+1, 2*p_(R+1)+1}. Recorded counts reject every R=17--95
and every odd R=97--133, retaining both possible midpoint interpretations.
The larger-width exclusions depend on supplied measurements; counts through
40 were independently recomputed. Exhausting all arithmetic (d,q) at the
eight surviving small offsets leaves only the existing six reductions.

Consequently, a proposed successor to F_(31,435) must change the duration
model, add controller states, or explicitly restrict its residual domain.
Changing the successor alone cannot repair the rejected canonical periods.
This is a finite exclusion, not a proof that all larger depths fail. It
provides no new fast constructor. Do not turn a simulated variable-duration
excursion into a claimed recursive algorithm without an evaluation bound.

The [new observation obstruction](../../head-observation-obstruction.md) proves
that a uniform summary based only on an observed prefix's full history
cannot determine the full return period. The useful strengthening is
inside the actual F_(31,435) family: two explicitly certified invariant
prefixes have reduced head streams (4,3) and (6,3), both of period two,
while arbitrary hidden suffixes execute A^939 and A^941 per visible lap.

For a canonical tail with period p_m, their weighted full returns are
lcm(939,p_m) and lcm(941,p_m). Since 939 and 941 are coprime, taking the
gcd recovers p_m exactly. Initializing the normalized suffix at A^15(R_m)
also makes either physical midpoint bit equal to epsilon_m, because both
clock constants are odd. These two return-plus-midpoint queries therefore
recover the complete canonical pulse count with constant width overhead.

This is a precise obstruction to treating a short observed period as
the full-state return. It is also an exact reduction showing that a
uniform algorithm on these apparently simple families still has to solve
the original counting interface. It is not an exponential lower bound.
The canonical root orbit avoids both invariant families, so a separate
canonical-specific construction remains possible.

Both all-suffix identities have finite inactive-boundary certificates,
checked independently in Python and C++ through all 939 and 941 sweeps.
Eleven focused tests pass, including 2,500 arbitrary-small-suffix family
transactions, primitive periods, and literal physical midpoint recovery.

The canonical head-separation diagnostic now covers 18 complete laps.
At L=64, different canonical states share 1,808,218 successive head
values while their gate branches differ immediately. The shortest
separating window in residual-return time is 3,850. This rules out the
specific bound (L-16)^2, but establishes no asymptotic growth law.
Discovery and direct pair checks cost over 61 million physical sweeps,
explicitly recorded; these are diagnostics, not acceleration.

**Next acceptance test:** a proposed recursive summary must handle both
certified product transactions with the correct suffix phase, return
multiplicity, weight, and physical midpoint. If it discards the suffix,
it needs a separately proved canonical restriction that excludes this
ambiguity before counting the orbit. The Catalan constraints and the
16-zero section alone do not do so. Continue seeking a canonical recursive
identity with a construction-cost bound; do not promote head-only
compression into a general return verifier.

The alternative canonical head-word grammar obstruction still requires
a new canonical-specific argument. Neither the generic invisible-suffix
theorem nor the finite long-window witnesses settle it. The original
subexponential counting goal remains active.

## Previous: target residual construction, not template compression

The [reset-word investigation](../../reset-word-construction.md) changes to
reset-event time and tests the apparent grammar compression there.
It proves that constructing the physical reset-word grammar is equivalent,
up to constant factors, to constructing the first-coordinate word of the
canonical F_(31,435) orbit. The fixed 112-reset template can be inserted
or extracted on the grammar itself, without expanding its word.

At L=50 the full word has 104,832 symbols and the simple shared grammar
has 690 rules. Removing the known template leaves 936 variable symbols,
with a 361-rule grammar. Reinserting the template gives 434 rules. These
are representations of supplied words, not constructors from L. All
31 audited laps were enumerated, costing 803,628 physical sweeps; the
independent family check costs another 801,839 sweeps. Eight tests pass.

Weighted grammar descent does locate a physical time and recover the
first two cells. It does not yet recover the terminal midpoint bit.
Two mass-five cycles have identical infinite head histories but opposite
terminal bits; this rejects a generic head-only decoder, while leaving
canonical-specific formulas open. A fabricated L=18 template word passes
the root-marker and two-cell constraints but predicts duration 935 instead
of the actual 468. Those constraints do not verify canonical realizability.

**Keep working on these two targets, in this order:**

1. **Canonical recursive construction.** Work directly with F_(31,435)
   and a variable-depth return section. Seek a family allowing internal
   state-dependent resets and retaining enough suffix information for
   exact successor, duration, and midpoint queries. The first useful
   milestone is two successive reductions in the same family, with their
   full-suffix identities checked. The eventual requirement is unbounded
   closure and a subexponential construction/evaluation bound; two finite
   reductions alone do not establish it. The failed fixed sixteen-cell
   peel and head-dependent-exponent variants are not new candidates.
2. **A head-word grammar obstruction.** This requires a new separation
   theorem for canonical head histories. Existing full-branch itinerary
   bounds do not apply to this projection. Exact residual substring
   counts give finite concatenation-rule lower bounds 64,86,115 at
   L=31,35,50, but no asymptotic theorem. Their shortest distinguishing
   windows have lengths 10,59,122, so a bound of just L-16 already fails.
   A polynomial window bound would give a period-relative obstruction
   for a genuinely additional class of methods.

Do not prioritize more additive-clock fitting, ordinary transfer matrices,
fixed-branch grammars, or compression ratios measured only after orbit
enumeration. A new experiment should test a specified recursive identity
or separation statement. Neither a subexponential counter nor an
exponential lower bound on the canonical period has been proved. The
original goal remains active.

## Previous: exact optimization of additive reset-clock sums

The [multi-clock attempt](../../reset-clock-sums.md) allows signed sums of
periodic reset impulses, hence sums of unit-numerator floor terms for
the physical head. Averaging over period shifts proves that arbitrary
clock moduli may be reduced to divisors of the true period without
increasing clock count, including with signed real coefficients.

The attempt supplies an actual optimizer for a given reset word at
prime-power period, using a minimum-change labeling of its divisor tree.
A separate sparse certificate solves some twice-prime cases. General
periods receive exact support and prime-factor distance lower bounds.
The algorithm is polynomial in the supplied word length; that length is
the already-enumerated period, not the physical width.

In 31 complete canonical audits, all 13 certified signed optima equal
one clock per reset. This includes exactly 48,160 clocks at L=35 and
104,832 at L=50, even allowing negative weights and arbitrary moduli.
At L=31 only lower bounds are obtained; it is not called an exact optimum.
The run charges 803,628 discovery sweeps, and eight focused tests pass.

These are rigorous finite minima and scoped representation theorems,
not an all-length asymptotic impossibility proof. They do not cover
general numerator floor terms as a single primitive, nested floors,
state-dependent clock selection, or nonlinear decoding. No canonical
algorithm with subexponential construction cost was obtained.

Do not extend additive-clock fitting as the primary lead without a new
ingredient. The next positive candidate needs an explicit operation
outside fixed additive pulse sums, together with a canonical domain and
a construction-cost bound. The original goal remains active.

## Previous: the first concrete modular-clock candidate is rejected

The [single-floor chart test](../../modular-clock-obstruction.md) investigates a
specific arithmetic escape from the sparse-rational theorem: physical
occupancies represented by modular affine clocks with optional scale,
offset, and affine drift. Such a coordinate has the form
a*t+b+c*floor(d*t+e), and its increments take at most two values.

Canonical reset heights alternate between two and a height at least three.
Two consecutive resets therefore expose increments -1, +1, and a larger
positive value. A chart can cross at most one reset and can cover at most
L+2 consecutive states. Any explicit full-lap cover in this model needs
at least ceil(p_L/(L+2)) charts, even with arbitrarily large moduli and
free discovery. This is an all-length canonical obstruction, rather than
a failure on the inadmissible isolated modular face.

A bounded two-floor extension repeating the first two descents works at
L=3,4 but fails at L=5, time 7 (predicted head 5, actual head 4). This
does not exclude arbitrary multiple-clock formulas. Six tests and a
25-lap audit pass; the latter explicitly charges 766,048 simulated sweeps.

Do not expand a search for one-floor-per-coordinate charts in physical
time. Sums of floors, nested floors, nonlinear decoders, noncontiguous
residue domains, and arithmetic reparameterizations of return time remain
outside this theorem. None is promoted here to a new successful candidate:
the next attempt needs an explicit formula or transaction before a larger
search. The original subexponential counting goal remains active, and
exponential canonical period growth remains unproved.

## Previous: exact temporal transfers cannot remain small

The [temporal-transfer theorem](../../temporal-transfer-obstruction.md) closes
another specific continuation: completing the compact two-column history
relation as a small time-homogeneous linear transfer. If its output is zero
at every positive nonreturn before p_L and nonzero at p_L, a unit-duration
transfer has dimension at least p_L. A polynomial duration matrix of
dimension d and maximum entry degree W must satisfy dW>=p_L.

The proof uses an antitriangular Hankel minor. It permits nondeterministic
paths, signed weights, finite fields, arbitrary coefficients after the
first return, and no physical-state decoder. Thus signed cancellation is
not a cheap way to remove all spurious histories from the current partial
relation. This goes beyond the earlier deterministic unique-marker bound
and is independent of the sparse-coordinate-formula theorem.

The modular/reset review did not produce a new admissible arithmetic
transaction. The old isolated modular face remains outside the canonical
Catalan domain. The concrete new result is the aggregate-transfer bound,
not an implemented modular counter or a proof against all modular methods.

Next work must use a mechanism outside both representation classes:
nonlinear modular/reset computation, a genuinely succinct transfer with a
proved evaluator, or recursively constructed long-duration summaries.
A single z^p self-loop is a one-state representation of the root series,
so binary-encoded long durations can escape the transfer bound; constructing
that duration from L without first counting the orbit remains the task.
Likewise, a final nonlinear test of a linear output is not covered.

The theorem does not prove exponential canonical period growth. It proves
that explicit bounded-duration transfers cannot turn a nonsubexponential
canonical orbit into a subexponential construction. The active goal remains
open. Seven focused tests and the exact audit pass, including 960 signed
duration transfers and all-field rank witnesses on small canonical laps.

## Previous: a bound for branch-changing sparse rational trajectory formulas

The [new theorem](../../sparse-trajectory-obstruction.md) rules out compressing
an orbit into a small explicit collection of sparse rational formulas
for its coordinates. For N distinct states of mass M, the total chart
support charge C satisfies N<=(M+1)C. Large binary-encoded exponents,
changing gate branches, nonconsecutive parameter domains, and explicitly
listed residue cases are allowed. A shared scalar-formula library gives
a quadratic rather than linear size bound, with the same consequence
for subexponential complexity.

For the complete physical canonical lap, C>=p_L/(L+1). For charts of
the certified F_(31,435) section endpoints, the lower bound loses only
another polynomial factor. Therefore these representations are
subexponential only when the period itself is subexponential and direct
simulation already qualifies. This is an unconditional relative-to-period
bound, not a proof that p_L is exponential or that all counting is hard.

The new ingredient relative to the fixed-guard and flat affine obstructions
is the bounded number of integer-level crossings of a sparse rational
function. It handles branch-changing endpoint formulas and applies even
when their discovery is free. A bounded-depth loop-tree corollary requires
depth Omega(L/log L) to cover exponentially many steps with polynomial
state mass and polynomial support/leaf counts. Arbitrary nesting is not
excluded.

The next arithmetic attempt must make a substantive escape: floor/mod or
succinct branch selection, genuinely deep parameterized recursion with a
cost bound, or aggregate return weights that do not reconstruct every
intermediate endpoint. Do not start fitting more explicit polynomial or
rational trajectory charts. A formula for the period as a function of L
is also outside the theorem, but none has been constructed.

The exact padding correction below remains a useful starting identity,
but a list of sparse rational charts for its iterates is now ruled out as
an asymptotic acceleration of long canonical orbits. The two remaining
questions are how to select modular/reset behavior arithmetically on the
canonical domain, and how to combine its elapsed weights and midpoint
information without paying once per section endpoint. Naming those
questions is not yet a candidate algorithm.

Validation includes eight passing unit tests, 2,106 exact scalar-formula
checks, 28 complete small canonical chart covers, three independently
rerun period examples, and a floor/mod scope counterexample. The original
goal remains active; no general impossibility result is claimed.

## Previous: direct padding obstruction and the correction identity

**Recommendation: concentrate on canonical-compatible dimension reduction,
with one bounded algebraic experiment before another large search.** We
still have no established subexponential canonical counter or concrete
recursively closed candidate. This is a research priority, not a claim
that the missing algorithm is close.

The continuation proves a new restriction on the latest promising control.
For fixed nonnegative q, the first image of the root under F_(d,q,n) has
head at most q+1. At q=435 an exact finite cone certificate sharpens this
to head 2 for every n>=436. Thus the direct right-padding image cannot
be invariant when it removes two or more coordinates. Here n is the
reduced-family width, so physical length is n+16. See
[the proof and scope](../../exploratory-leads.md#5-direct-positive-power-padding-is-obstructed)
and [the reproducible audit](../../padding_obstruction_audit.py).

The next experiment should start from the exact identity

    F_(d,q,n) iota_r = B_(d,q,r,n) iota_r F_(d,0,n-r),
    B_(d,q,r,n) = P_(d,n) A_n^(q+r) P_(-d,n).

This explicitly identifies the extra evolution absent from the easy
inverse-power family. The closest previous attempts are direct padding
and the failed parameter reflection. The additional ingredient is the
exact correction operator, with a proved obstruction to discarding it.
It does not yet escape the old long-time evaluation bottleneck.

1. **First deliverable: an explicit candidate that handles this correction.**
   Derive a changed embedding or a section allowing intermediate states
   outside the padded image, and state its exact domain, endpoint map and
   accumulated weight. Check canonical initialization immediately. Allow
   branch changes; merely recording the intervening branch word repeats
   the grammar obstruction. If no such formula can be specified, record
   that result before implementing another enumerative constructor.
2. **Only then test recurrence and cost.** The candidate must be applicable
   again after its first reduction, with controlled parameter growth and
   cheap sweep-power evaluation. To exploit the existing Catalan table
   solver, aim to reach o(n) remaining coordinates while charging every
   intermediate construction. Include midpoint recovery for the physical
   count, not just a formal family period. A fixed number of removed
   coordinates or orbit-sized discovery does not meet this target.
3. **Keep direction perturbations as a secondary diagnostic.** The unusual
   finite shortness of the uniform forward orbit is worth explaining, but
   more atlas entries alone do not improve counting. Use changed directions
   to challenge a stated invariant or identity. Gate reordering is already
   conjugate and should be used as a coordinate choice, not another period
   search.

Do not reopen BDD tuning, ordinary branch-word compression, fixed-block
memoization, the rejected ARRIVAL wiring templates, or cap persistence as
the main counting project without an ingredient that addresses their
specific recorded limitations. The new padding obstruction does not rule
out first-return sections, transported embeddings, canonical-only methods,
or subexponential counting in general. Keep those distinctions explicit.

Validation: the new standard-library audit passes 4,081 prefix-mass checks,
195 cone comparisons and 2,304 correction-identity checks, and independently
replays the canonical family's first root image at four widths. It computes
no new canonical period. No broader experimental search was run this round.

## Previous: exploratory leads and a modified family with real reduction

The user requested experiments and play with leads. The
[completed exploratory batch](../../exploratory-leads.md) finds the exact identity
F_(d,-r,m+r) iota_r = iota_r F_(d,0,m), with
iota_r(a,z)=(a+r,z,0^r). It preserves the formal weights and reduces a
modified mass-equals-width root problem to an arbitrarily smaller
dimension. Taking that dimension to be ceil(sqrt(n)) gives a genuine
subexponential counter for this inverse-power family using explicitly
constructed Catalan tables.

This is a positive control for the desired mechanism, not a solution of
the original dynamics. The tempting reflection (d,q)->(d+2q,-q) fails
already at dimension three. The canonical F_(31,435) has no established
transfer to the easy family. Other embeddings or identities would need
their own proof and construction-cost bound.

The batch also proves a cheap root-preserving conjugacy for every fixed
gate ordering. The physical midpoint must be decoded through that
conjugacy. Direction changes are different dynamics: finite exhaustive
atlases show that the original forward update often has a much shorter
root cycle than its perturbed versions. Those observations justify
further exploratory comparisons, not an asymptotic conclusion.

## Previous: arithmetic induction and its evaluation cost

The [completed induction attempt](../../arithmetic-induction-closure.md) unifies
the canonical reductions in F_(d,q)=P_d A^q E, with E(a,z)=J^a(0,z).
Finite arbitrary-suffix certificates prove the chain
F_(3,1) -> F_(5,0) -> F_(15,15) -> F_(31,435), removing a total of
16 coordinates. The last parameters overlap the older sixteen-cell
renormalization; the added result is a reusable normal form and verified
reduction procedure, not a newly discovered standalone sixteen-cell map.

The original asymptotic requirement is still unmet. The current evaluator
executes exactly p_L-1 sweeps during the period pass, for remaining
dimension at least three. Fewer family steps do not remove that cost.
An explicit-state powering variant handles enormous exponents but costs
the full Catalan state space of the remaining dimension.

The next uniform zero-prefix weight fails on two admissible states with
the same head. Allowing a state-dependent exponent also gives incorrect
endpoints. A bounded search of 64 further zero prefixes finds no new
certificate; its interval failures and resource limits do not prove that
no such section exists.

Stop treating additional fixed-depth reductions as an asymptotic result.
A continuation must preserve richer endpoint information or find a
different shrinking section, while controlling the construction and
evaluation of the residual sweep powers. Reduction to o(L) coordinates
could make a finite-state terminal solver useful, but no cheap sequence
of reductions or midpoint reconstruction has been proved.

## Previous: deep arithmetic transfer attempt

The [deep attempt](../../arithmetic-flux-attempt.md) now includes complete
canonical period and midpoint checks at L=31,35,50. Exact nested summaries
compose guards, weights, and root markers in O(L) arithmetic, but their
constructor builds almost one leaf per Q return in all three cases.
The largest reused block has one return. An arbitrary-depth grammar
obstruction now covers this fixed-guard construction, including its
variable saturated-injection leaves. Stop tuning that constructor.

An independently reviewed all-width theorem gives first return from
(H,0^8,z), H>=9, to the same section after H+22 sweeps, reducing canonical
states to C_(L-8). Two exact five-sweep suffix identities also have proved
canonical entrance guards. The induced map differs from every power of
the original map already in reduced dimension three, and natural next
zero-prefix doublings fail at actual roots. This fixed-depth reduction
does not yet control the cost of an iterated reduction.

A modular branch-changing loop was proved but its whole domain violates
the third Catalan prefix constraint. A surviving successor needs such an
arithmetic branch-changing operation on canonical admissible states and
a family closed under suffix composition, with a bound on construction
and iteration cost. No such family was obtained. The original counting
goal remains open; 234 focused tests validate the components and limits.

## Previous: four parallel relaxations

All four branches are [completed and compared](../../parallel-relaxations.md).
The exact temporal-flux transfer now counts all fixed-t cycles at every
growing width in polynomial time; t=3 has a proved rational generating
function. This supplies actual canonical state-space structure, but does
not identify the canonical orbit or control costs when t grows.

Prescribed physical drives now have exact long-input response formulas
with composable ordered prefix guards. The all-zero canonical drive leaves
that regime at its first reset. The separate open carry-chain theorem
changes memory wiring and must not be applied to canonical sweeps.

Two negative conclusions change priorities:

- The tested flat affine accelerator obeys p<=M(M-2)E, with E explicit
  section returns. At M=L+O(1), it saves only a polynomial factor even with
  perfect motif discovery. Stop tuning this template as the primary
  subexponential lead; a successor must construct motif bodies recursively
  or use a different summary.
- Prefix abstractions retaining k=o(L/log L) cells leave a logarithmic
  period-bound gap at least L log4-o(L). Excluding any fixed set of short
  periods also leaves Catalan exponential base four. Tighter constants in
  these bounds do not meet the relaxed accuracy goal.

The next meaningful construction must handle the canonical root while
compressing long temporal structure, including reset events. The new
transfer constraints and driven-block identities are concrete ingredients;
they are not evidence that such a construction is already available.

## Previous arithmetic attempt

The [arithmetic return attempt](../../weighted-return-variants.md) now constructs
a phase-skipping operation: exact injection powers, guarded affine motifs,
and symbolic certification on residue classes. A separate verifier proves
a quadratic primitive-period formula and midpoint for every mass
M=518q+260 at width 12. Its four repeated blocks represent a number of
section returns linear in q, using a fixed certificate.

This is a variable-mass result, not a canonical counting advance: the
displayed family excludes M=width, and all 36 canonical experiments have
zero guarded-loop jumps. Other widths and residues still exhaust budgets;
moduli grow and no cost bound controls the number of motifs or cases.
The next substantial target is induction on composed arithmetic blocks
with changing boundaries, exact weights and midpoint access, and a
representation-size bound applicable at M=width. Collecting more isolated
fixed-width polynomials is insufficient. Nested induction is not yet
implemented.

The previous [direct space–time counting attempt](../../spacetime-counting.md) implements
both the period and physical midpoint bit, without an assumed counting
oracle. Its 91 tests pass, but the representation provably needs
Omega(p_n/n) distinct queries. Completed benchmarks use about 1.69–3.79
queries per orbit step; seven of 22 cases exhaust a 250,000-query budget.
Stop this exact-block cache template. This is a failed candidate, not an
asymptotic advance.

There is currently no constructed, surviving mechanism giving the target
bound. The next counting proposal must supply an explicit operation that
skips between different phases, together with a way to control its cost.
Renaming a return map, a full-state cache, or the unresolved period as that
operation is insufficient. The arithmetic construction above gives such
an operation in restricted parameter families, with the all-width cost
control still missing. Likewise, failed templates do not prove
that all simple methods are impossible or that new mathematics is necessary.

## Earlier work and its remaining gaps

**Previous structural result, Round 56: a boundary normal form.**
Let h=depth(C). If the actual rooted bulk has C[-1]=h+1 and both h and
h+1 map to h+1 in one lap, a three-cell front decreases exactly when
its cap is the root R_(h+3). More generally the decreasing b-cell caps
in this sector have Catalan(b-2) explicit normal forms. This theorem
holds at all periods. Both observed canonical three-cell states lie
in the sector and have non-root caps. See [Round 56](../../round56.md) and
[the proofs](../../boundary_ancestry.md).

The missing invariant must now justify returns to the boundary. A
sufficient theorem would put every future canonical three-cell boundary
in this sector and exclude its root cap. Neither statement is proved;
the sector already fails at the canonical four-cell state at width 441,
so it cannot serve unchanged as an invariant of every width.

Exact backward reconstruction characterizes the canonical empty seed.
Two decreasing root caps with the exact rooted canonical bulks at widths
436 and 437 trace to nonempty 32-cell seeds, with full forward replay.
These reject a bulk-only claim at those widths; they do not exclude a
joint cap/bulk predicate. The all-even symbol filter also admits the
second example. An ancestry budget expiring is not a nonreachability
certificate. Avoid another enumeration of the same initial boundaries;
the next work needs a closure argument or a new joint invariant.

Canonical lassos cannot repeat. Consequently bounded bulk period would
force the transient length to tend to infinity. The required period
bound and permanence from width 436 remain open, and no subexponential
physical pulse-counting consequence follows from the current results.

**Previous structural effort, Round 55: permanent-front positivity.**
The conjecture remains open. Every canonical carrier contact episode is
finite, so no fixed contact can remain a strict interior cap contact
forever. A fixed cap contact k could persist only by reaching the cap's
right endpoint, n=k, infinitely often. The 46-cell factor alone cannot
justify keeping its two surrounding cuts forever deep in the cap.

The next sufficient theorem is a three-cell barrier. Let a be the carry
entering the actual rooted bulk C and M_C its one-lap map. Prove that
every canonical state at width m>=436 with mu=3 has M_C^2(a)!=a. The
preperiod drops only by one, and precisely when this equality holds;
therefore the desired boundary classification and mu_436=3 would prove
mu_m>=3 by induction. Both three-cell states found through width 5,000
pass the stronger check that a lies outside M_C's two-value image
envelope. This is finite evidence, not the boundary classification.

Alternatively, track a certificate that transfers among changing
contacts. Preserve canonical reachability and bulk phase in either
approach, including possible period doubling. A coherent noncanonical
period-8 example develops a front for 105 steps and then loses it, so
coherence and power-of-two periods alone are insufficient. See
[Round 55](../../round55.md) and [the proofs](../../contact_episodes.md).

Round 54's equal-size cancellation and stronger shrinking law remain
proved. It independently reconstructs canonical data through width
250,000 and recovers the 46-cell factor. Its adversarial erosion result
concerns an enlarged relation that freely replaces the bulk. See
[the cancellation theorem](../../cap_cancellation.md) and
[the earlier obstruction's scope](../../cap_boundary.md). This user-authorized
structural branch has no demonstrated subexponential counting consequence.

**Whirling follow-up, Round 53:** the original Round 14 audits already
contain the guarded-swap factorization and failed rotating-frame approach.
Do not propose those as new. The bounded check of four other/natural
ordinary-whirling encodings rejects every order/direction choice at n=3;
all share the same five-state diagram. The precise guarded/lazy variant
remains unidentified with a published model. Further internal
work needs a new identity or representation, not another generic whirling
or defect-density experiment. See [Round 53](../../round53.md).

**Reference packet; outreach declined.** The
[review packet](../../review/README.md) isolates the exact Catalan permutation,
its counting target, and selected arguments. A definition-level comparison
finds a specific difference from ordinary cumulative-coordinate whirling;
it does not exclude other encodings. The materials remain available for
internal research; the outreach draft has been deleted. No external review
has occurred, and failed templates alone do not establish novelty or
general hardness. The supplied long
overview is [reconciled with later rounds](../../review/ledger-reconciliation.md),
including the finite length-69 result and the remaining all-width gaps.

**Completed token-position test, Round 52:** no transaction protocol was
found. Path-register charge is linear in each occupancy. Together with
full-sweep charge this rules out three such registers and two alternating
gate milestones for every register bound B>=3, even on the canonical
length-three execution. At B=3, an exhaustive search also rejects all
9^12 endpoint wirings with one additional persistent scratch switch, whose
boundary values are unrestricted. All candidates fail by the fifth gate;
independent Python replay checks all 60,546 survivors of the first four.
Stop these templates. More controller memory, different registers, and
other token-position interfaces remain open, but require a new explicit
invariant before another search. No counting algorithm follows. See
[Round 52](../../round52.md) for the proof, scope, and reproduction.

**Proposal leading to Round 52, Round 51:** let the token's position select the
gate, using permanently wired paths between distinct internal control
milestones. Round 50's fixed-entry-per-gate charge contradiction does not
apply unchanged. At proposal time this interface was untested. A
separate common-period corollary already rules out unique complete memory
encodings implementing every Snaperz state even with such internal control:
length four has cycles of lengths 3, 5, and 6. Require either a canonical-only
invariant or multiple persistent auxiliary encodings, then prove a concrete
shared-register transaction before a larger search. A compositional fourth
cell, initialization, stopping/counting, and a width bound are still required.
See [Round 51](../../round51.md) for the exact scope and stop conditions.

**Completed shared-register test, Round 50:** no faithful encoding was
obtained. Cyclic path registers implement increment/decrement at width
one, but a unique phase-independent data code plus an independently
encoded gate clock is impossible even on the length-three canonical
orbit. The proof uses a four-boundary affine relation and rotor charge,
not invalid gate orders. Exhaustive searches reject all 8^8 direct
wirings and all 9^10 wirings for one specified persistent auxiliary-bit
encoding that escapes the theorem. General small-treewidth encodings
remain open. Stop these wiring templates; further work needs a concrete
joint data/phase memory invariant or a different encoding, not a larger
blind search or a full solver. See [Round 50](../../round50.md).

**Width-based proposal, Round 49:** target polynomial-size ARRIVAL encodings
with small treewidth. Haslebacher's ICALP 2025 algorithm runs in
2^O(w log^2 N), so quadratic switch count alone is not fatal under this
additional solver theorem. Round 49 proves that threshold counting adds
only constant treewidth, and our fixed-mass graphs realize the required
lcm periods at width at most three. The new missing component is a
faithful neighboring-cell interface with a proved width bound. Test two
overlapping gates with persistent shared storage and a construction that
extends to further cells; a joint-orbit table does not qualify. No such
encoding is known. See [Round 49](../../round49.md) for the source, counting
lemma, novelty check, and conditions for further work.
The later [cube-root budget update](../../arrival-budget-update.md) also admits
quadratic-size graphs without this additional width condition.

**Completed component test, Round 48:** a positive pair gate at fixed mass
s has a proved optimal ceil(log2 s)-switch construction, including reset,
persistent scratch, and direct arithmetic initialization. But any one
fixed-entry, single-exit reusable gadget supporting all masses through B
needs at least ceil(log2 lcm(1,...,B))=Omega(B) reachable switches. This
follows from the common recurrent period of rotor-router invocation maps,
and allows nonunique encodings and scratch that never resets. Stop the
private O(log n)-switch variable-mass component route: n independent
universal components would exceed the original size-only ARRIVAL budget.
Round 49's treewidth-dependent solver and the later cube-root general
solver permit larger graphs, without invalidating this size lower bound.
The later [linear-size isolated construction](../../rotor-readout-obstruction.md)
matches this component bound, with a static mass label and an external
decoder. It supplies no neighboring-cell interface. Its readout theorem
also excludes reusable bit/branch ports at finite horizons without linear
switch cost. Do not promote the component to a full reduction or start
building a solver. See [Round 48](../../round48.md) for the lower bound and the
[new budget](../../arrival-budget-update.md) for the surviving algorithmic target.

**Original applicability proposal, Round 47:** investigate a faithful,
scheduled Snaperz encoding into O(n log n) ARRIVAL switches. That target
has a proved 2^O(sqrt(N) log N) decision algorithm. A new threshold-counter
lemma reduces exact marked-edge counts to a polynomial number of such
decisions with O(N) graph size; it avoids treating arbitrary switching
flows as actual run profiles. The occupancy/control encoding is missing.
First construct or refute a reusable pair-gate gadget under a stated
binary/complementary memory invariant, including scratch-state behavior.
This specification falls outside Round 41's direct unary and fixed-count
encodings, but that does not prove it implementable. Do not build a full
ARRIVAL solver until a faithful encoding and acceptable size bound exist.
See [Round 47](../../round47.md) for the proof, source, and stop conditions.
Its original O(n log n) target is now relaxed to O(n^2) by the verified
October 2026 solver; its exact counting reduction remains applicable.

**Strategic correction after Round 46:** the least forward distance b_n
across the proposed bridge satisfies b_n=(-(n+732938)) mod p_n. For
p_n>n+732938 it is exactly p_n-(n+732938); the complementary case is
solvable by a polynomial-length scan. Bridge-distance computation and
canonical period computation are therefore equivalent up to polynomial
overhead. Uniform endpoint construction does not make the missing theorem
an algorithmically smaller task. Retain the proved cut and prefix tools,
but move primary effort to candidate selection until an explicit new
identity supports a bridge construction. See Round 46, section 6.

**Uniform extension attempt, Round 46:** gate cancellation proves an
all-length reflection cut with shift r-1, and a fixed 81-step certificate
extends the recovered prefix's phase law to q -> 82-r-q. A shrinking-prefix
induction proves that every canonical length n>=64 reaches P after 780
section returns, at sweep 366482. These supply two uniform ingredients.
However, keeping the next 834 returns works only at n=69 for all n>=57:
dual finite evaluations cover 57-255, and an E_256 prefix certificate
excludes every larger length by one differing coordinate. Any further
extension must change the bridge pattern and bound its construction cost;
the failed fixed counts must not be presented as an induction. See
[Round 46](../../round46.md) for proofs, exact scope, and reproduction.

**Infinite-family audit, Round 45:** the 16-cell first-return identity gives
467 M_r <= p_(16+r) <= (466+r) M_r, so explicit iteration of the reduced
map has the same exponential-versus-subexponential period classification.
Padding the fixed 56-cell reflection prefix with arbitrary longer tails
fails at tail length 388, even after the 93-sweep shift. The general
reflection bridge gives a return multiple 2a+b+2(n-1)-d, but no unbounded
length sequence with cheaply constructed bridges is known. Proving the
canonical branch is sufficient; exhaustive uniqueness over all phases is
unnecessary for period computation. See [Round 45](../../round45.md).

**Length-69 proof attempt, Round 44:** the user authorized deriving the
phase-23 mechanism. The reflection side now has an all-tail factorization
proved by fixed-prefix boundary checks. Two exact finite evaluations select
phase 23 and derive the primitive period by reflection plus short
non-return witnesses. The 780- and 834-return computations are still explicit;
their closed symbolic derivation and an infinite-family mechanism remain
open. See [Round 44](../../round44.md). This result does not reopen generic
hierarchical compression without a closure theorem.

The [shared-wait follow-up](../../canonical69-shared-wait.md) identifies the
mechanism behind the first `(14,39)^20`: an independent 27-cell cycle
repeats until a 42-cell prefix wakes. The latter prefix is exactly 102
sweeps after the saved width-50 auxiliary job, whose first-event clock
is 71,209. Thus floor((71,209-102-1)/3,430)=20, with a checked endpoint
and terminal parity for the complete block. This is an application of
the existing inert-boundary rule, not twenty shrinking two-cell moves.
The smaller wait and canonical entrance still require literal work;
discovery additionally traversed the complete width-69 lap. Do not
promote this shared finite structure into an unproved recursive counter
or continue fitting the number of repeated phase corrections. Retain
the linked inputs as a test for a genuinely nonliteral wait constructor.

**User-authorized polynomial attempt, Round 43:** the user relaxed the
objective to include polynomial-factor gains and authorized one bounded
guard-index experiment. That run is complete. Indexing improves the existing
grammar constructor by 2–3x where both modes finish, while complete indexed
counting remains 88–241x slower than streaming scalar simulation on completed
cases. Different-state reuse stays at 1–4 sweeps, with no observed growth in
mean useful block length. See [Round 43](../../round43.md) for all successes and
failures. Keep the implementation as a diagnostic and stop tuning this
attempt. The lower bound permits a polynomial improvement in principle;
this experiment supplies no evidence for one. A new proposal needs an
argument addressing useful block length and total construction cost.

**Update after Round 42:** ordered branch-word compression has now received
both a positive calculus and an all-length size audit. Exact guards and
root-marker counts compose in polynomial space, but any two Catalan states
have different branch itineraries within 2n-3 sweeps. Consequently an
ordinary grammar for a canonical return has Omega(p_n/n^2) rules. Even an
infinite-family construction in this representation is subexponential only
when direct simulation is already subexponential on that family. See
[Round 42](../../round42.md), §§6–8. Do not promote cache tuning, binary repetition,
or a different ordinary word compressor as an escape from this theorem.
Stronger parameterized grammars would need new exact evaluation semantics;
their name alone is not a surviving construction.

**Correction after the user's novelty check:** the balanced-boundary proposal
below is withdrawn as a recommended lead. It substantially overlaps the
failed hierarchy, interface, and tree-compression routes in notes §§7, 38,
49.1–49.4, and the existing open specifications in §55. No new structural
ingredient has been identified that escapes their documented failures.
The displayed recurrence is a sufficient-condition calculation, not evidence
that a new decomposition exists or that this avenue deserves renewed work.

User direction after Round 39: prioritize an exact subexponential counting
algorithm, rather than multiplicative improvements to the symbolic constructor.

The selective-refinement implementation remains a diagnostic tool. Further
window ordering, rank acceleration, and larger instance benchmarks are not
the lead research program. Round 39's improvements did not establish a
subexponential representation or construction bound.

## Withdrawn lead proposal: balanced weighted renormalization

Seek an exact decomposition of the canonical first-return computation into
subproblems of at most half the spatial size, carrying boundary information
that remains small under repeated composition. The output should retain
elapsed-time weights and support the midpoint observable needed for epsilon.
It need not describe every orbit state explicitly.

A concrete sufficient theorem would give a uniform, recursively closed
family of boundary problems with the following properties:

1. The canonical problem is in the family.
2. A size-n problem generates at most exp(O(sqrt(n) log n)) smaller problems,
   each of size at most ceil(n/2).
3. The boundary descriptions, their construction, and the combination of
   their answers cost exp(O(sqrt(n) log n)) in total at that level, including
   exact arithmetic. No transition-history or orbit enumeration is hidden
   in this interface.
4. Combination produces an exact first-return weight and the information
   needed to locate/classify its midpoint; closure holds on the resulting
   boundary problems, not just the original canonical state.

These premises imply

    T(n) <= exp(O(sqrt(n) log n)) * (T(ceil(n/2)) + poly(n)),

and hence

    T(n) = exp(O(sqrt(n) log n)) = exp(o(n)).

The bound follows by summing sqrt(n/2^j) log(n/2^j) over recursion levels.
This is a sufficient theorem target, NOT a discovered decomposition.

An interface of O(sqrt(n)) bounded integer parameters could supply the
required number of types, provided its update and weighted composition are
also cheap and closed. A small instantaneous carrier is insufficient: the
entire sequence of boundary interactions over a long excursion can contain
far more information.

## Overlap with previously attempted structures

The ledger's two-slot ECO monodromy theorem says that only two deficits can
move after a base lap. It does not bound the number of different base states,
cycles, or boundary contexts encountered while composing many lifts. The
existing Xi recurrence reduces dimension by two and still traverses an
expensive return cycle. Neither theorem yields the recurrence above.

The one-off 16-cell reduction also fails closure: its image leaves the
shielded family. Reopening that calculation without an enlarged closed
boundary family would repeat a known dead route. A new attempt must track
its boundary defects explicitly, and prove a size bound on their evolution.

The unique-marker obstruction to small deterministic phase quotients does
not by itself rule out weighted programs or grammars for whole excursions.
Nevertheless, presenting such a grammar after orbit enumeration is not a
constructor. Its derivation and every intermediate description must obey
the same bound.

The first research deliverable should therefore be an exact boundary
composition identity and a closure argument, or a counterexample to a
precisely defined proposed boundary summary. Larger benchmark successes are
not a substitute for this deliverable. Tests on unrestricted generic states
must not be mistaken for lower bounds on the narrower canonical family.

## Two alternatives and their actual proof burdens

* **Subexponential period bound.** Proving log(p_n)=o(n) would already make
  direct simulation subexponential, including a second pass for the midpoint.
  The ledger's finite-range growth fits do not establish or refute such a
  theorem. There is currently no supporting structural bound, so this is a
  separate, lower-priority mathematical possibility.
* **A closed algebra for long-time aggregate queries.** Rooted predecessor
  counts from Round 35 suffice. A uniform algebra that composes/doubles the
  relevant queries with subexponential construction and intermediate sizes
  would solve the problem. Naming a counting oracle or finding small final
  diagrams does not provide that algebra. This route must exhibit closure
  and its cost before becoming another compiler project.

Width-controlled contraction is an example of a legitimate asymptotic
mechanism: the Markov–Shi result has cost polynomial in expanded circuit size
and exponential in width. It is not directly an algorithm for Snaperz, and
an exponentially long expanded time axis would defeat its bound even if
width were small. Both temporal compression and interaction width need
control here. Primary reference:
https://arxiv.org/abs/quant-ph/0511069

Meet-in-the-middle alone also misses the objective: replacing exp(c n) by
exp(c n/2) is still exponential. Generic matrix powering misses it if the
matrix has Catalan dimension. Faster exact solvers miss it if their matrices
remain exponential.

## Rule for subsequent rounds

Before recommending another lead approach, identify its closest previously
attempted route and the precise new ingredient that escapes the recorded
obstruction. A desired runtime recurrence and a restatement of its missing
lemma are insufficient. Only after that novelty check should implementation
or a new proof attempt be proposed. No such new ingredient has yet been
identified for the balanced decomposition above.
