# Hard recursive powers and a permanent color-one cut

The hard erasure jobs spend 74--80% of their literal gate work inside
ordinary power queries longer than 100 sweeps. The dominant recurring
435-step interval comes from the known deletion code of the all-one
sixteen-cell prefix. Profiling these requests gives a useful structural
result: **every color-one state has a directly recognizable permanent
balanced cut and a silent prefix with only two possible contact rows.**

This theorem is not a fast endpoint construction. In every color-one
query actually encountered by the three hard jobs, that prefix occupies
the entire query. Its marker histories and terminal visits are trivial,
but its endpoint still needs computing. This identifies a concrete
class that a new return transformation would need to handle.

## 1. A permanent cut from the three-cell invariant

Use one-based cell and cut indices. Let c_k(x) indicate that the first
k coordinates have total mass k, with c_0=c_n=1. The established
[three-cell color](round38.md), for initial coordinates (a,b,c), is

    chi = [b>=2 and c>0]       if a=1,
          [a>=3 and c>0]       if b=0,
          [b>=2]              otherwise.

It is invariant under the ordinary sweep. In particular chi=1 forces
c_2=c_3=0: in each defining case the first two coordinates have mass
greater than two and the first three have mass greater than three.

For chi(x)=1 define

    m(x) = min { k>=2 : c_k(x)=1 }.

The final cut ensures existence, and m>=4.

**Theorem.** For every color-one Catalan state x and every t>=0,

    m(A^t x) = m(x).

The prefix u=x[:m] is silent under its own ordinary dynamics. Its only
possible proper balanced prefix has length one. If x=u||z, then

    A^t(x) = A^t(u) || A^t(z).

**Proof.** The [local contact rule](contact-observer.md) says

    c_(k-1)(t)=0  =>  c_k(t)=c_k(t-1),          1<=k<n.    (1)

Here the left column is at the updated time. It follows directly from
the gate: a prefix height can enter or leave zero only when the updated
height immediately to its left is zero.

Color invariance makes c_2 zero at every time. Equation (1) then makes
c_3 constant; because it is initially zero, it remains zero. Induct
through k=m-1. If m<n, one more use of (1) makes c_m constantly one;
if m=n it is the fixed boundary column. Thus the first contact beyond
the first cell stays at m.

The prefix height H_(m-1) is positive, while H_m=0. Nonnegativity gives
x_m=1-H_(m-1)=0. This holds at every time. The gate across the cut m
therefore does nothing. The prefix evolves by its own sweep, always
ends in zero, and is independent of the suffix. This proves all claims.

The proof combines existing color invariance and contact locality. It
does not require bounded occupancies, a supplied period, cycle discovery,
or recognition as one of the previously solved wave families.

## 2. Marker profiles and contact lattice

For a whole block u with chi(u)=1 and m(u)=|u|, every contact row on
columns 1,...,m is one of

    e_m,              e_1 + e_m.

Both occur. If the first coordinate exceeds one, successive sweeps
decrease it by one until it equals one. If it equals one, color one
forces the second coordinate to be at least two; the next head is
therefore at least three. Hence its integer contact-row lattice is
exactly

    Z e_1 + Z e_m,

a saturated rank-two lattice at arbitrary width and occupancy. This
extends the previously proved contact shape for the primitive silent
three-cycles and cap-four waves to the entire color-one block class.
It puts no useful upper bound on the period.

The full block's terminal-one count is zero at every horizon. Its
full eroding marker never moves. If there is an initial balanced
one-cell prefix, that marker is deleted on the first positive sweep.
These, together with the empty marker, are all initial markers. Thus
the only unknown in an arbitrary-time profile of a recognized whole
block is its ordinary endpoint. Its supplied clock is already known.

For a general color-one state the recognized prefix is a certified
shield, not necessarily the largest shield or the full erasure core.
`barrier_cut` validates the explicit word and recognizes this prefix
in O(n) coordinate work. It returns None outside color one, which is
not evidence of erodibility.

## 3. What proper-prefix completion can do on these blocks

At every phase of a whole color-one block, a proper-prefix completion
has only two possibilities: no proper balanced prefix, or the singleton
prefix (1). That singleton has erasure time one. Therefore **no
proper-prefix completion jump advances this block by more than one
sweep**, even if all proper-prefix erasure codes have already been
cached.

This is a limitation of that jump mechanism. Independently derived
endpoint formulas, previously constructed full-width powers, or a
discovered full-width loop can bypass it. Indeed the earlier analytic
wave kernels already do so on a subclass. The statement is not an
asymptotic lower bound for arbitrary algorithms, and does not assume
exponential canonical periods.

## 4. Where the hard jobs spend their work

`QueryCostEngine` observes the unmodified recursive profile schedule.
For each query, its exclusive cost is its inclusive cost minus the
inclusive costs of its direct children. Summing exclusive costs over
all queries recovers the engine totals exactly, including cap exits.
Cached calls are included. Observer lookups and retained states have
separate counters and explicit caps; they supply no answers to the
engine. Reporting and serialization costs are outside those counters.

The cold audit reproduces every baseline engine work counter and every
full deletion time for the three saved hard jobs:

| Input width | Erasure clock | Total literal gates | Gates in powers >100 | Share |
|---:|---:|---:|---:|---:|
| 50 | 366482 | 11008201 | 8854705 | 80.4% |
| 42 | 73100 | 1488026 | 1113319 | 74.8% |
| 48 | 70968 | 1461717 | 1098313 | 75.1% |

The common origin is the exact code

    C(O_16) = (436,437,...,451).

A proper-prefix jump therefore requests A^435 on its initial suffix.
There are 328 direct width-34 requests with that origin in the width-50
job, and 67 width-26 requests in each job. These are call counts, not
claims of distinct or independently costly queries. Nearby durations
434,432,... arise from related prefixes with earlier arrivals.

Every color-one query encountered is a **whole** barrier power; there
are no color-one code queries or proper-barrier power queries. Across
all horizons, their exclusive gate work is respectively 4862022,
442545, and 442420. The new shield recognizer consequently supplies no
smaller factor on these observed inputs.

For a representative 435-step whole-barrier request in each job,
independent replay finds the following largest proper balanced cuts:

| Job width | Power width | No proper cut | Singleton cut | Largest observed occupancy |
|---:|---:|---:|---:|---:|
| 50 | 34 | 347 sweeps | 88 sweeps | 10 |
| 42 | 26 | 355 sweeps | 80 sweeps | 10 |
| 48 | 26 | 345 sweeps | 90 sweeps | 10 |

The exact inputs and endpoints are saved in the audit. These are
actual expensive requests outside the previously solved cap-four
families, rather than unrelated examples selected for easy formulas.

## 5. Literal overlap and validation

For direct literal work owned by powers longer than 100, record each
input state and its first owning query. Subsequent identical states
account for 1163500, 134570, and 131273 gates: 13.1%, 12.1%, and 12.0%
of those powers' gate work. Occurrences whose owner differs from the
first recorded owner account for 892985, 80120, and 77301 gates.
This latter measure is not a complete pairwise cross-query overlap
statistic. The recording is a paid diagnostic, not a new cache policy.
It offers no evidence that state-level reuse removes most of the cost.

The permanent-cut identity is independently checked on all 2985
color-one states among the 6917 Catalan inputs of widths 1--9. Each
check compares an isolated prefix sweep with a full-state sweep and
checks the unchanged cut. Fresh replay verifies all three full hard
deletion codes, the representative powers, and C(O_16). Total fresh
reference work is 518276 sweeps and 23710455 local gates. Five focused
tests cover schedule preservation, cost partitioning, repeated calls,
origin attribution, cap cleanup, the small transition domain, and
arbitrary-width high-occupancy examples.

The audit records hashes of its sources and reused fixtures. Its
observer uses 263662, 44610, and 43798 retained records at peak, separate
from baseline engine storage. None of these ledgers claims complete
bit complexity or resident-memory accounting.

## 6. Research consequence

The useful next mathematical problem is endpoint powering on whole
color-one blocks, or a return transformation that avoids constructing
those powers individually. A candidate should first handle the saved
width-26 and width-34 requests and then exhibit a parameterized rule
with a construction bound. Solving only the fixed clock 435 cannot
establish an asymptotic canonical bound.

Recognizing more barriers or adding event compression does not address
these particular requests: the entire block is already a barrier and
its event readout is settled. The permanent-cut theorem and rank-two
lattice are valid structural results; the canonical subexponential
counting problem remains open.

Implementation: [color_one_barrier.py](color_one_barrier.py),
[query_costs.py](query_costs.py). Reproduction:
`python query_cost_audit.py`. Evidence:
[results/query-costs.json](results/query-costs.json).
