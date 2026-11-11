# Exponential contact profiles and a symbolic completion rule

**Outcome.** The full forward construction of the
[erodible contact transfer](periodic-contact-transfer.md) cannot itself
give an exp(o(n)) canonical counter. At supplied period t its first row
already forces exp(Omega(t)) distinct temporal boundary profiles, even
after quotienting by time rotation. This is a uniform construction bound,
not an inference from the size of one implementation.

There is a second, more targeted obstruction. The first eighteen temporal
columns of the canonical width-twenty orbit, of period 470, admit exactly
**2^73-1** locally valid next-column histories. Their rotation classes
number at least **20,095,176,522,849,554,101**. The supplied prefix is a
real canonical prefix and starts in I_16. Repeating its time history k
times gives a valid supplied period 470k and exactly 2^(73k)-1 such
continuations. The original width-twenty state remains a full erodible
completion at every k.

**Constructive result.** A three-phase boundary test rejects all 2^73-2
mixed choices as a family, leaving the unique all-low completion. The
period-470 prescribed-prefix search now finishes with four states. The
proof works for the entire independent-choice family at every size,
so this is symbolic spatial pruning, not a larger enumeration cap.

The subsequent [generic suffix counter](symbolic-suffix-counting.md)
handles compressed fixed words and word families without this motif
recognizer. Its cost is exponential in the remaining suffix width and
polynomial in the supplied circuit size; circuit construction for unknown
canonical histories remains a separate requirement.

These are bounds on **locally admissible profiles retained by a forward
construction**. The profiles need not all extend to complete erodible
states. The results do not rule out constructing only globally
coaccessible profiles, stronger equivalence quotients, symbolic sets of
profiles, direct scalar aggregation, or constructions restricted to a
specified physical width and its full initial state. They are not minimal
automaton bounds or lower bounds on unrestricted canonical counting.

The subsequent [fixed-lookahead theorem](fixed-lookahead-obstruction.md)
extends the explicit-profile obstruction to every fixed number of future
spatial columns, checked jointly. It also constructs root-anchored,
primitive false positives at supplied period 2p_n. Globally proved suffix
incompatibility and symbolic profile families still escape that model.

Code: [contact_profile_obstruction.py](contact_profile_obstruction.py).
The accompanying [coaccessibility generator](contact_column_coaccess.py)
removes dead temporal search branches, and
[contact_prefix_completion.py](contact_prefix_completion.py) performs the
charged canonical-prefix experiments.

## 1. The excluded forward construction class

Fix the temporal period t. A frontier records the complete flux word f
and next-cell requirements e over that time circle. Its height is fixed
by the minimum-zero contact normalization. Consider constructions that
retain every frontier reached by legal temporal columns satisfying:

* the exact local gates and cyclic temporal closure;
* a nonnegative outgoing prefix surplus with at least one zero;
* the necessary next-prefix inequality at every specified next occupancy.

They store distinct frontier words explicitly, possibly identifying time
rotations, before global spatial acceptance is decided. This includes
both existing forward contact constructors and the new temporal
coaccessibility pruning. An algorithm that proves entire families cannot
reach spatial acceptance before generating them escapes this model.

## 2. A first-row lower bound at every period

Choose a nonempty binary cyclic word b of length t with no adjacent ones.
Interpret its ones as reset times. Define the first occupancy column by

    h_r = 1 + distance forward from r to the next reset.

At a reset h_r=1; at every other time h_(r+1)=h_r-1. The absence of
adjacent resets makes h_(r+1)>=2 whenever h_r=1. The first-column gate
therefore gives the exact outgoing frontier

    f_r = h_r-h_(r+1),
    e_r = h_(r+1)-1  if h_r=1, and -1 otherwise.             (1)

The height profile is h_r-1, which is nonnegative and has minimum zero.
At a specified next occupancy, the current height is zero and e_r>=1,
so the next-prefix test passes. Thus every word b contributes a retained
frontier. It is recovered from f by b_r=1 iff f_r<0, proving injectivity.

The number of cyclic binary words without adjacent ones is the Lucas
number L_t, with L_0=2, L_1=1 and L_t=L_(t-1)+L_(t-2). For example it
is the trace of the t-th power of the two-state adjacency matrix that
forbids a 1-to-1 transition. Removing the all-zero word leaves L_t-1
distinct frontiers. Each time-rotation orbit has at most t members:

    #stored frontier classes >= ceil((L_t-1)/t)
                              = exp(Omega(t)).             (2)

This remains true after exact temporal coaccessibility: every displayed
column already closes cyclically and has the required contact. Its
eventual spatial extendibility is a separate question.

For the original width n, the first n states of the canonical root
trajectory have heads n,n-1,...,1. Hence p_n>=n. Constructing the full
forward contact graph at t=p_n therefore requires exp(Omega(n)) explicit
states, even if that period were supplied for free. No unproved
exponential growth of p_n is used. Pruning only after this graph has
been built cannot recover a subexponential construction cost.

## 3. An exact independent-choice family with very small local values

Let r>=1 and choose nonnegative delays d_1,...,d_r. Concatenate r copies
of the following incoming frontier motif, inserting d_j extra idle
symbols after its first symbol:

| Motif phase | Incoming flux | Next occupancy requirement | Incoming surplus |
| ---: | ---: | ---: | ---: |
| 0 | -2 | 2 | 0 |
| 1 | 0 | unspecified | 2 |
| 2 | 0 | 0 | 2 |
| 3 | 1 | unspecified | 2 |
| 4 | 1 | unspecified | 1 |
| 5 | 0 | unspecified | 0 |

Each inserted idle has flux zero, unspecified requirement and surplus
two. The period is t=6r+sum_j d_j. The fluxes sum to zero and the displayed
surplus is exactly the contact normalization.

The next occupancy column is forced to have, on each motif,

    (2, 0, 0, 0, b_j, b_j),

with extra zeroes at the inserted idle times. The reset at phase three
permits b_j>=1. At phase five the next motif requires occupancy two.
If b_j>=2, the decrement branch forces b_j-1=2, hence b_j=3. If b_j=1,
the reset branch returns to occupancy two. These are the only choices:

    b_j in {1,3}, independently for j=1,...,r.              (3)

Every branch respects the next-prefix requirement. Its outgoing surplus
is positive except that b_j=1 gives zero at phase five. Therefore the
whole column has a contact exactly when at least one low choice occurs.
The all-high assignment is the sole excluded assignment:

    number of admissible columns = 2^r-1.                  (4)

The two choices produce different outgoing profiles: on a zero-delay
motif their outgoing fluxes are respectively

    low:  (0,0,0,0,1,-1),
    high: (0,0,0,-2,1,1).

Thus all columns in (4) are distinct, and time rotation leaves at least
ceil((2^r-1)/t) classes. The local occupancies never exceed three and
incoming surpluses never exceed two; large integer values are not the
source of this bound.

For zero delays, a primitive binary choice word of length r gives an
outgoing profile of primitive temporal period 6r. A temporal symmetry
must preserve the phase-five locations of negative flux -1 (or the
phase-three locations of -2), so its shift is divisible by six; it
then induces a symmetry of the choice word. At least
2^r-2^(floor(r/2)+1) binary words are primitive, by summing the counts
of words of all possible smaller periods. Thus reducing repeated output
histories to their primitive periods does not remove the exponential
family either. This is still a statement about local profiles, not full
physical orbit periods.

## 4. The family occurs at actual canonical prefixes

With zero delays and r=1, the incoming motif is the boundary after the
first two cells of the canonical width-four cycle. One phase has head
history (2,1,4,3,2,1) and second-cell history (0,3,0,1,1,1). Repeating
that legitimate prefix history r times gives the zero-delay family
with supplied period 6r. Its original canonical completion is still
valid. A short input history therefore does not justify identifying
all its possible longer-period continuation profiles.

More directly relevant to the certified suspension, the frontier after
the first eighteen cells of the width-twenty canonical period-470
trajectory is exactly the r=73 motif family with delays

    (32,0,...,0).

This identity is checked symbol by symbol from an independently replayed
root lap. Equation (4) consequently gives

    2^73-1 = 9,444,732,965,739,290,427,391

locally admissible next columns. There is no terminal column, because
the incoming height sometimes equals two. The first seventeen cells
have exactly one admissible next column, and it leads to this frontier.
Thus the explosion occurs at the next row of the prescribed-prefix
construction, rather than during unconstrained first-head discovery.

Repeating the canonical temporal prefix k times repeats its 73 independent
choice segments k times. It gives 2^(73k)-1 columns at period 470k, with
at least ceil((2^(73k)-1)/(470k)) rotation classes. Every prescribed
prefix comes from a real erodible canonical orbit. At the root phase it
starts (20,0^17), so any full completion would lie in I_16. This does not
assert that every partial choice has such a completion, or that any
particular completion is canonical at its new width.

## 5. Polynomial-delay temporal generation and a compact degree count

For a fixed initial occupancy v, backward bitsets at each temporal layer
record two sets: occupancies that can close back to v, and those that can
close while still encountering a zero surplus. Decrement and zero branches
are bit shifts or singleton tests. The reset branch is a suffix-range
test. The current zero-contact mask is added to the second set.

Every enumerated temporal prefix is then known to have a completion.
The iterative depth-first traversal visits at most t nodes per emitted
internal column and uses no recursive Python call stack. For each initial
occupancy, preprocessing takes t rows of operations on O(t)-bit integers;
there are at most t+1 possible initial occupancies. This gives polynomial
space and polynomial delay in t, with total work polynomial in t times
one plus the number of emitted columns. It does not make that output
count polynomial.

Replacing the backward Boolean sets by integer counts gives a compact
exact degree calculation. Suffix sums aggregate reset choices without
enumerating profiles. For each initial occupancy this uses O(t^2)
integer operations; the integers have O(t log(t+1)) bits. At contact
states, the contact-required count is replaced by the unrestricted
closing count; elsewhere it propagates the contact-required count.

This separate calculation confirms 2^73-1 for the actual period-470
frontier in 470 layers, with 305,354 counted occupancy examinations and
442,740 suffix additions. The independent motif proof explains that
number without relying on the counting implementation.

The period-470 forward completion experiment now reaches its 20,000
frontier cap after completing only the initial row. The exact degree
bound above explains why increasing this cap is not the next useful
step. A useful continuation must count or reject entire profile families
before explicit spatial expansion. The next section supplies such a
rule for this entire motif family: it reduces the completion problem to
a single two-cell suffix. General canonical selection remains unresolved.

## 6. A three-phase pattern forces the next cell to be terminal

Suppose an incoming frontier, with normalized heights H, has a phase a
with

    H_a=1, f_a=0, e_a=0,
    f_(a+1)=1, e_(a+2)=1.                                 (5)

The next occupancy column must have x_a=0. The zero-input gate forces
x_(a+1)=0. At the next phase its pre-gate occupancy is one, while the
incoming requirement fixes x_(a+2)=1. Its outgoing flux at a+1 is
therefore zero and its outgoing requirement is also zero. Its outgoing
surplus there is H_(a+1)+x_(a+1)-1=0. A further physical cell would be
required to have occupancy zero following a zero-surplus prefix, which
violates the Catalan inequality.

Thus **every possible next cell is terminal**. There is no internal
continuation. The sole possible terminal column is x=1-H, and it exists
only if every H<=1 and all incoming occupancy requirements agree.

Every low choice in (3) creates pattern (5) in the outgoing frontier,
at motif phases three, four and five. Every admissible first column
contains at least one low choice, so the following cell must be
terminal. But any high choice produces an outgoing height of three,
making that terminal cell impossible. Consequently:

* Every mixed low/high profile has no spatial completion.
* The all-low profile has exactly one completion, a terminal cell.
* The all-high profile was already excluded by the contact condition.

**Uniform completion theorem.** For every r and every nonnegative delay
list, the incoming motif frontier has exactly one accepting suffix. Its
length is two, so its suffix generating function is precisely z^2.

This proof handles 2^r-1 profiles together. The recognizer checks the
incoming motif family in linear time, including rotations, and generates
only the all-low column. The next column is then terminal. It avoids
the forward-construction model in section 1 by proving spatial
nonextendibility before materializing the discarded profiles.

## 7. The period-470 completion is now finished

With the symbolic rule enabled, the first seventeen temporal cells of
the canonical width-twenty cycle have a **four-state** completion graph.
There is exactly one completed state, at total width twenty. Starting
after the eighteenth cell gives the uniform two-cell suffix just proved.
The 2^73-2 mixed profiles are rejected as a family; their columns are
never enumerated. This upgrades the earlier capped spatial search to
an all-width finite certificate for that prescribed prefix.

For the eighteen-cell prefix repeated k times, the same theorem applies
with 73k motifs and repeated delay blocks. Its unique completion still
has width twenty and is the original canonical state. Thus this fixed
prefix history cannot supply wider erodible suspension examples by
allowing a multiple of its temporal period.

The prefix itself was obtained from a paid full reference lap. No
subexponential constructor of the canonical temporal history is provided.
The rule also does not cover arbitrary frontier families. It demonstrates
a provable symbolic acceptance calculation over an exponentially large
local superset, rather than a general solution for canonical pulse counts.

## 8. Verification

Tests compare the coaccessibility generator with the original generator
on every tested reachable frontier through period eleven, and compare
its degree counts with literal enumeration through period nine. The
prefix compiler is checked against independent all-state temporal-prefix
matching at small widths. The motif tests enumerate every low/high choice
for small families, verify primitive output periods, and independently
reconstruct both canonical source prefixes.

Tests also verify that every small mixed motif profile has zero next
columns, the all-low profile has one terminal column, and the symbolic
recognizer works under every time rotation. Complete small spatial graphs
with and without the rule have identical accepted counts. The original
period-468, seventeen-cell prefix still has exactly one completion, at
total width eighteen; the period-470 prefix is now certified as described
above. No subexponential canonical algorithm has been established.

The complete controls, charged reference laps, exact degrees, capped
unpruned runs, and seven direct source hashes are in
[results/contact-profile-obstruction.json](results/contact-profile-obstruction.json),
reproduced by [contact_profile_audit.py](contact_profile_audit.py).
