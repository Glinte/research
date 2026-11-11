# Recovering clocks and midpoint bits from an endpoint relation

**Later simplification:** the [canonical membership parity theorem](canonical-membership-counting.md)
proves `epsilon=M mod 2` for n>=2, where M is the number of terminal-one
states in the root orbit. The section and run counters now use that
identity, retaining no section-time or run-interval list. For the run
counter, M is the sum of the positive run lengths. The phase-location
formulas below remain correct historical derivations, but their time
lists are no longer necessary. The saved original audit reflects the
earlier implementation; the current tests verify the new zero-list
storage and the same exact pulse counts.

**Result.** For a state already on the terminal-one section, its next
return clock is the size of the fibre of its next endpoint. Consequently,
an exact sufficiently compact endpoint relation could supply clocks by
counting valid input words, without learning a separate timestamp rule.
The canonical period and physical midpoint bit can then be recovered
from the weighted section cycle. Relations at widths n and n-1 also
batch a whole positive terminal run and its following zero run in two
endpoint queries.

This is a conditional counting route, not a subexponential algorithm.
The implemented full relation constructor enumerates C_n. The later
[erodible event-rank theorem](erodible-event-rank.md) rules out the proposed
uniform subexponential-bond long-event relation in aligned binary
coordinates, even with a supplied clock. Other representations and direct
scalar fibre counts remain open, as does a subexponential bound on the
number of terminal runs. The theorem does not assign a whole gap to
an arbitrary interior state, such as the saved lazy eroder jobs.

There is also a useful positive control: the first-event relation
truncated to clocks one and two has an exact **56-state** aligned binary
weighted automaton, independent of n. This includes the same erodible
witnesses requiring exponentially many deterministic output states.
Thus the deterministic event-selection obstruction cannot be promoted
to an event-relation rank obstruction. Fixed-power rank bounds concern
a different map.

## 1. The fibre-clock identity

Let A be a permutation of a finite set X and S a section. For every x
whose cycle meets S, define the positive next hit

    tau(x)=min {t>=1 : A^t(x) in S},
    F(x)=A^tau(x)(x).

For y in S, let s be its preceding section state and let q>=1 be the
number of A steps from s to y, with no intervening visit to S. Then

    F^-1(y) = {s, A(s), ..., A^(q-1)(s)},
    |F^-1(y)| = q = tau(s).                               (1)

These states are distinct. Every one has y as its next positive hit;
every other state either has an earlier section hit or belongs to a
different cycle. This also covers a cycle with only one section state:
then s=y and the fibre is the entire cycle.

For Snaperz, use X=C_n and S={x:x_last=1}. The full pre-deletion endpoint
is F(x); the usual endpoint after deletion is D(x)=F(x) without its last
cell. Appending one recovers F, so either endpoint interface determines
the same fibres.

All true preimages of an erodible target are erodible, because c is
A-invariant. Thus (1) holds unchanged if the full domain is restricted
to E_n. This is a mathematical restriction; an evaluator must still
exclude spurious preimages outside its promised domain when counting.

**The section hypothesis matters.** At width four, R_4=(4,0,0,0) reaches
the all-one state after three sweeps. That endpoint's fibre has size six,
the return time from the preceding terminal-one state. Applying (1) to
R_4 itself would therefore give the wrong answer.

## 2. The complete canonical counting interface

Start at s_0=1^n, which equals A^(n-1) R_n. Iterate F on this section
until it first returns to s_0. Write the distinct section states as
s_0,...,s_(M-1), with s_M=s_0, and put

    q_i = |F^-1(s_(i+1))|,
    a_0=0,  a_j=sum_(0<=i<j) q_i,
    p=sum_(0<=i<M) q_i.                                  (2)

Equation (1) proves that these are the actual physical return clocks.
First return on the section gives exactly one primitive ordinary lap,
so p is the canonical period. No physical state inside a skipped gap
has terminal one. If p is even, the physical midpoint bit is therefore

    epsilon = [ (p/2-(n-1)) mod p in {a_0,...,a_(M-1)} ].  (3)

For odd p set epsilon=0. The required pulse count is
`(1+epsilon)p-n+1`. Thus endpoint recovery and fibre counting suffice for
both required observables; a separate midpoint predictor is unnecessary.

This charges M endpoint and fibre queries and M retained section times.
It does not assert that M is small. In particular, replacing ordinary
sweeps by section visits is not by itself a subexponential mechanism.

### Batching whole terminal runs

For n>=2, let x be the first state of a positive terminal run. The
preceding state ends in zero, and its final gate must create one by
`(a,0)->(a-1,1)` with a>=2. The result is Catalan, so its penultimate
cell is at most one. Hence x ends in `11`. Write x=y||1, where y belongs
to the width-(n-1) terminal-one section, and set

    v=F_(n-1)(y)=w||1,
    b=|F_(n-1)^-1(v)|.

By (1), b is y's next positive section clock. For 0<t<b, the prefix
A_(n-1)^t(y) ends in zero, so the boundary gate against the appended
one is inert. The full state keeps its terminal one for exactly b states,
at times 0,...,b-1. At time b the final gate is `11->20`, giving

    z=w||2||0.

This is the first state of the following zero run. Put

    x'=F_n(z),
    a=|F_n^-1(x')|-1.

The full fibre at x' contains the last positive state of the preceding
run and all a zero states. Thus a is exactly the zero-run length, and
x' is the next positive-run beginning. These formulas use two endpoint
queries and two fibre counts for a complete run pair.

The all-one state is a positive-run beginning: its inverse is
`(2,1,...,1,0)`. Start there and repeat the two-width update until it
returns. If the successive positive and zero lengths are b_j,a_j, record
the positive intervals `[t_j,t_j+b_j)`, where t_0=0 and
t_(j+1)=t_j+b_j+a_j. Their total length is p; in (3), replace the set of
section times by the union of these intervals. Width one is the separate
fixed-point case p=1, epsilon=0, pulses=1.

If R is the number of positive runs, this charges 2R endpoint queries,
2R fibre counts, and R retained intervals. It can be preferable to the
M-query section counter when positive runs are long; with isolated
terminal ones it doubles the number of queries. Neither M nor R has a
subexponential bound here.

All these states are erodible on the canonical orbit. Removing an
appended one preserves c, so the lower-width y is erodible too. It need
not belong to its own width's canonical cycle. A kernel that covers
only canonical inputs would therefore need an additional scope proof.

## 3. What a compact relation would have to guarantee

Suppose a supplied, exactly evaluable relation K(x,y) is one precisely
when F(x)=y, with non-events zero. If K has a spatial weighted-automaton
or matrix-product description of bond dimension D on aligned Dyck words,
fixing a target y and summing over valid input words counts its fibre.
A Dyck-height counter enforces nonnegative prefixes and final height zero.
This uses O(nD) live counters and polynomially many arithmetic operations
in n and D. No enumeration of the C_n inputs is needed.

For endpoint recovery, fix the input and sum over valid output
completions of each proposed prefix. Exact 0/1 semantics and uniqueness
of F mean those sums determine the next output bit. Repeating obtains
the endpoint with polynomially many contractions. This argument still
works with cancellation inside the representation; following an arbitrary
nonzero internal path would not be a valid replacement.

Integer counts need exact arithmetic with controlled bit lengths, or
modular arithmetic sufficient to reconstruct an integer at most C_n.
A kernel known only over F_2 would supply parity, not the fibre size.
The constructor and coefficient bit costs must also be charged.

There is a substantive promise issue. Correctness only on E_n x E_n,
with arbitrary behavior elsewhere, is insufficient for these sums.
One sufficient interface is exactness on every Catalan pair with at
least one erodible member: erodible input rows have the unique correct
endpoint, and erodible target columns have exactly their true preimages.
The part with both states nonerodible may remain unspecified. Alternatively,
provide a separately efficient exact restriction of the counted language.
Training only on erodible examples does not establish either guarantee.

If the relation constructors at n and n-1, D, coefficient arithmetic,
and R all have subexponential cost in n, the run update and (3) give the
desired counter. Alternatively, the section version needs only the
width-n relation and a bound on M. None of those
missing long-time bounds is inferred from this conditional statement.
In fact, the later [erodible event-rank theorem](erodible-event-rank.md)
proves D>=2^floor((n-27)/14) at every n>=41 for this aligned binary
interface. Its identity submatrix lies wholly in E_n x E_n, so the
stronger mixed-domain exactness requirement cannot evade the bound.
Its witness targets nevertheless all have the easily computed fibre
size 2k. The representation obstruction does not transfer to the scalar
fibre-count function.

A direct transfer using root-appended power witnesses needs additional
structure. Root appending preserves erodibility, but does not universally
produce an all-one suffix at the next event: the erodible input
`(1,2,0)||(5,0,0,0,0)` first hits the section at time 52, with endpoint
`(2,0,1,2,0,1,1,1)`. Thus a common root suffix cannot simply be replaced
by a common all-one event suffix in a spatial-rank proof. This negative
control is recorded in `test_erodible_power_rank.py`.
The later successful transfer uses two roots: one delays interaction,
and the second supplies the event clock. It does not assume the false
single-root suffix rule.

## 4. A constant-size short-event relation

Retain the terminal one in the output, so input and output are both
Dyck words of length 2n. Let K_2 represent only first events at times
one or two, rejecting larger waits. It is the disjoint sum

    [Ax=y and y_last=1]
      + sum_z [Ax=z and z_last=0] [Az=y and y_last=1].      (4)

For a fixed input there is at most one accepting choice: the intermediate
state, when needed, is Ax, and the terminal test selects the clock.
Consequently all complete coefficients in (4) are zero or one, over
every field.

The four-state binary sweep transducer has output lag zero in N and
one in T,S,R. Convert it to an aligned input/output relation by storing
the output bit read but not yet emitted. Its possible states are

    (N,empty), (T,0), (T,1), (S,0), (S,1), (R,0), (R,1).

On each aligned pair, append the requested output bit to the pending
buffer, compare against the transducer's emission, and retain the
unmatched suffix. At the end it must match the final emission. This
gives seven states for the one-sweep relation.

The two-sweep relation uses a pair of such states, summing over the
intermediate bit at each position: 49 states. On Catalan words, the
last occupancy is zero or one and is detected by the penultimate bit.
Requiring that intermediate bit to be zero and the output bit to be one
implements the filters in (4). The direct sum therefore has dimension

    7+49=56.                                               (5)

Deleting the known final `10` gives the requested endpoint. No clock
is supplied in advance. This is a relation accepting a unique output,
not a deterministic transducer emitting that output before validation.

The same distinction holds in physical-cell coordinates. With alphabet
{0,...,n}, a one-sweep relation stores a carry and the previous requested
output cell, giving at most (n+1)^2 states. The analogue of (4) has bond
at most (n+1)^2+(n+1)^4. These are upper bounds, not minimality claims.

In contrast, the erodible short-event deterministic lower bound also
holds when cells are read and emitted as whole occupancies. Its two
completions have different first output cells, so the machine cannot
emit even one output cell before reading the completion. Equal states
after two distinct witness prefixes would then produce equal complete
endpoints on the common first completion, a contradiction. The same
2^floor((n-10)/2) bound follows. The argument for fixed powers likewise
extends to physical-cell deterministic transducers because their two
powered heads differ. This does **not** extend the binary spatial-rank
proof to physical-cell linear representations.

For a section target with full gap q, K_2 counts only min(2,q) preimages.
At width four the all-one target has q=6 but the short kernel counts
two. A bounded-clock training promise therefore cannot supply a full
clock by fibre counting unless the whole relevant fibre is covered.

## 5. Verification and next work

[event_fiber_counting.py](event_fiber_counting.py) constructs the complete
finite endpoint table by enumerating every Catalan cycle. It then discards
the construction's time labels and recovers clocks solely by counting
endpoint rows. The [audit](results/event-fiber-counting.json) reproduces
periods, midpoint bits, and pulses through width eleven using both
section and whole-run iteration. Domain states, physical sweeps, retained
relation rows, fibre counters, and endpoint queries are charged. The
full-domain constructors use 82499 states and sweeps across those widths.
The exponential constructor prevents a speed claim.

Separately charged physical laps measure the remaining run burden:

| Width | Period | Terminal-one states M | Positive runs R | Run-counter endpoint queries |
| --- | ---: | ---: | ---: | ---: |
| 28 | 7520 | 78 | 78 | 156 |
| 35 | 201661 | 56320 | 19586 | 39172 |
| 50 | 439822 | 71672 | 71672 | 143344 |

The six larger controls at widths 16,20,28,35,40,50 use 671545 physical
sweeps and 29469346 gate evaluations. They are measurements from literal
orbits, not executions of an unconstructed compact relation. In particular,
batching terminal runs does not eliminate the iteration bottleneck.

[short_event_relation.py](short_event_relation.py) implements the seven-
and 56-state relations and a height-constrained fibre-counting dynamic
program. Its [audit](results/short-event-relation.json) compares every
section target through width nine against min(2,q), using separately
charged full-table construction only as a reference. The dynamic program
itself enumerates no Catalan states.

Eleven focused tests cover all small one-step binary relations, every small
short-event input/output pair, the full endpoint fibres, primitive period
and midpoint reconstruction, whole-run lengths, promise and truncation counterexamples,
and the existing exponential deterministic witnesses including individual
64- and 128-bit signatures. Tuple gates independently check the physical
claims. The physical-cell linear-rank question remains open; the tests
do not infer it from the binary result.

```sh
python event_fiber_counting.py results/event-fiber-counting.json
python short_event_relation.py results/short-event-relation.json
python -m unittest test_event_fiber_counting test_short_event_relation
```

Learning should now target direct fibre cardinalities, nonlinear endpoint
rules, or relations in a different encoding or proved smaller domain.
The exact universal small-bond binary relation is ruled out. Test
endpoint extraction and fibre cardinalities separately; construction,
domain validity, and run-iteration costs still need bounds before any
replacement supports the original subexponential counting claim.

The subsequent [inverse counting audit](inverse-silence-counting.md)
proves a simple fibre formula on inactive-prefix targets, but measures
the remaining expensive cases: three exceptions at canonical width 50
account for 296356 sweeps. Its complete recursive counter obeys an exact
clock-conservation law, so delegation to smaller prefixes alone supplies
no elapsed-time saving. The saved expensive targets are more informative
learning tests than the many easy short fibres.
