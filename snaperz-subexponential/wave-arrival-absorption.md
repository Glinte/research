# Exact wave growth under incoming singleton arrivals

The [quiet-boundary coverage test](canonical-packet-coverage.md) leaves
incoming interaction as the next issue. A balanced prefix first interacts
by pulling the suffix head, rather than injecting a unit into its head.
Moving the spatial cut one cell left expresses that pull as a singleton
prepended to the suffix. For the explicit cap-four waves this operation
has a complete phase criterion: some phases absorb the singleton into a
wave one cell longer, and every other phase leaves this wave family.

This gives an exact driven block, with arbitrary waiting times handled
arithmetically. It also gives a repeated-input identity for the larger
packet family. Actual canonical examples cross incoming contacts using
these rules. A stronger all-phase exclusion closes the even-width
applicability question: only four tiny packet phases are pair-compatible,
and every such occurrence receives an immediate interaction that leaves
the family. The prefix's arrival times still require construction; no
subexponential canonical counter is established.

The later [singleton-prefix theorem](wave-prefix-color.md) closes a
possible bridge after an unsupported arrival: every 1||W_n(t) has eta=1,
so none can lie on a canonical cycle, even when it is erodible. Longer
incoming prefixes are outside that obstruction.

Code: [wave_arrival.py](wave_arrival.py).
Tests: [test_wave_arrival.py](test_wave_arrival.py).

## 1. The one-arrival dichotomy

Write W_n(t)=A^t U_n for the explicit silent wave, n>=5, with phase
normalized to 0<=t<p=3n-8. Define the growing-width drive

    D_b(x)=A(1^b || x),    b in {0,1}.

This includes the same sweep and wiring as the original system. There is
no final deletion in D. On the successful wave trajectories below the
terminal coordinate is always zero, so D also agrees with the erasing
queue convention there.

**Theorem.** A singleton is absorbed into a wave if and only if

    t=0, or t in {1,4,...,p-3}.                           (1)

At these phases the following are identities of entire words:

    1 || W_n(0) = W_(n+1)(p+1),
    1 || W_n(t) = W_(n+1)(t+1),  t>0 satisfying (1).       (2)

Consequently one incoming tick gives phase p+2 in the first case and
t+2 in the second, at the new width n+1 and period p+3. It emits no
terminal unit. At all other phases, the prepended word has conserved
prefix color chi=0, whereas every wave has chi=1. With no further
inputs it can never reach this wave family. This last claim does not
assert erodibility or classify what an unsupported input does next.

**Proof.** Put k=n-1 and use the explicit background B_(k,s) and wave
formula from [the wave theorem](bounded-four-waves.md). Directly from
the background formula,

    B_(k+1,1) = 1 || B_(k,0),
    B_(k+1,2)[j+1] = B_(k,1)[j],    2<=j<k.              (3)

The k=4 endpoint uses its separately defined four-cell background;
both identities still hold. For t>0 in (1), the old pre-wave background
phase t-1 is zero, and the new phase at time t+1 is one. During outbound
motion, prepending a cell shifts the splice position from t to t+1;
(3) identifies both pieces. At reflection, both reflected positions
shift right by one. During return, the packet position changes from

    floor((p-t)/2) to floor((p+3-(t+1))/2)
                       = floor((p-t)/2)+1.

Thus (2) holds in all three parts of the wave formula. At t=0, the new
phase p+1 has packet position one and background phase one. Its word
is B_(k+1,1)+e_1=1||(B_(k,0)+e_0), with the same appended zero.

For the converse, the color of 1||x is one exactly when x_0>=2 and
x_1>0. The wave formula satisfies this exactly at (1). Away from the
last two returning positions, its head pair follows the three-cycle
background and has this property precisely at t=1 mod 3. The initial
phase t=0 is the extra case. The returning packet at positions one and
zero gives no further accepted phases. Color conservation excludes
all unsupported phases from the wave cycle after an ordinary sweep,
or any later ordinary sweeps. This proves the exact criterion.

## 2. Arbitrary supplied arrival times and compressed paired input

Given increasing arrival ticks s_1,...,s_q, maintain only width and
phase. An empty gap of g ticks adds g modulo the current period. At an
arrival apply (1)--(2). The constructor stops immediately before the
first unsupported arrival, or gives the exact endpoint at a supplied
horizon. Every processed terminal count is zero. It uses O(q) arithmetic
updates, with no literal source sweeps or wave-cycle construction.
Input validation also costs O(q). Explicit endpoint expansion costs
linear coordinate work in the final width.

There is a compressed input case requiring no per-arrival iteration.
For q>=0 arrival--idle pairs, that is input (1,0)^q, an initially accepted
phase satisfies

    D_0 D_1 repeated q times on W_n(t)
      = W_(n+q)(0),          if t=0;
        W_(n+q)(t+3q),       otherwise.                  (4)

Composition is read right to left within each pair. To prove (4),
represent phase zero by u=p and every other accepted phase by u=t.
The accepted values are exactly u=1,4,...,p. One pair sends
(p,u) to (p+3,u+3), so induction gives the formula. The duration is
2q, q cells have been absorbed, and the terminal count is zero.
The compact calculation takes a constant number of integer operations,
with bit lengths logarithmic in n+q. The input is specified as a power;
an explicitly listed arrival sequence would still have q entries.

## 3. A larger-packet identity preserves nonzero terminal counts

Let X(k,h,z)=(B_(k,0)+h e_0)||z be any valid packet state. Unlike an
ordinary packet return, the following identity needs no k>=h+2 promise:

    A^2(1 || X(k,h,z)) = X(k+1,h,A_m^2 z).               (5)

**Proof.** In the first sweep the new leading one pulls the complete
old head h+2. Checking the remaining background gates gives

    A(1 || X(k,h,z))
      = (B_(k+1,2)+h e_0) || A_m z.

The next sweep advances background phase two to zero. At its head
both the unperturbed and perturbed gates decrement, retaining the
extra h units. Both sweeps leave the final background coordinate
zero and send no flux into the suffix. This proves (5). It also
shows that the two pre-sweep terminal observations are z_last and
(A_m z)_last.

Iteration gives an exact compressed driven transformation:

    (D_0 D_1)^q X(k,h,z) = X(k+q,h,A_m^(2q) z),
    elapsed = 2q,
    terminal visits = sum_(0<=t<2q) (A_m^t z)_last.      (6)

The suffix deficit and its prefix inequalities are preserved by A_m,
so every displayed endpoint is a valid packet. The reference constructor
uses one charged shorter power query. Discovering that suffix cycle
requires at most 4^m states, giving 4^m poly(m,log(k+q+1)) bit work on
the compact input, with optional explicit expansion afterward.

Equation (6) uses ordinary sweeps without deleting terminal ones.
Its count can be nonzero. Applying it directly to an erasing queue
would incorrectly keep cells that should have departed. The silent
wave specialization in sections 1--2 does not have this problem.

## 4. Moving the cut inside an ordinary canonical computation

Suppose a full state is u||W_n(t)||v, with Catalan factors u,v and
v possibly empty. Evolve u by terminal erasure G and write b_s for its
deletion bit on tick s. The ordinary full evolution has the moving-cut
factorization

    A^T(u||W_n(t)||v) = G^T(u) || w_T || A^T(v),         (7)

as long as the driven wave w_s=D_(b_s) w_(s-1) accepts every arrival.

If the swept prefix ends in zero, its boundary is inactive. If it ends
in one, remove that cell from the retained prefix and treat it as a
prepended singleton for the wave. Its boundary gate and the rest of
the sweep are exactly D_1. The growing wave remains silent, so its
boundary with v stays inactive. This proves (7) by induction, including
all incoming pulls. The full terminal count is the ordinary tail's
count; it is zero when v is empty.

`absorb_prefix` constructs (7) until the first unsupported arrival,
prefix exhaustion, or an explicit work cap. It charges every prefix
erasure sweep, including the attempted tick that detects an unsupported
arrival. It then powers v with charged shorter queries. A budget exit
reports only the processed duration; it does not infer future silence.

The same moving-cut identity applies to (6) when the actual prefix
deletion word is (1,0)^q. That word must be certified or constructed.
It is not a free incoming schedule. Since each arrival consumes one
prefix cell, such a block has q<=|u| in a fixed finite physical state.

There is also a useful limit: an erodible full input cannot absorb its
entire nonempty prefix while all arrivals remain in the wave family.
Afterward the wave would be a permanent silent balanced prefix. By the
[prefix monotonicity theorem](eroding-prefix-invariant.md), every
balanced prefix of an erodible state is itself erodible, so its
deletion stream is finite and consumes every cell. On a canonical
input with such a decomposition there must therefore be an
unsupported arrival, after at most |u|-1 accepted arrivals. This bounds
the number of successful growth events, not the time spent waiting for
them. It supplies no fast constructor for the prefix deletion times.

## 5. Stronger even-width exclusion: every phase of a long packet

The incoming identities allow a stronger applicability audit than the
earlier exclusion of packet sections alone.

**Theorem.** If k>=5 and k>=m+2, no phase of any closed packet cycle
X(k,h,z) can occur as a contiguous subword of a state in either even
sector S_0 or S_1. In particular it cannot be a canonical suffix at
even width, regardless of when one tries to apply the packet rule.

**Proof.** A subword of a sector state must be compatible with one of
the two pair alignments: every complete internal pair at that alignment
must be good, of the form (0,even) or (odd,odd). For the packet cycles
in the theorem, their first five coordinates already fail both
alignments at every phase.

During formation and passage of the outgoing train, and its subsequent
collision, the leading fragment is one of

    (a,2), a>0;        (1,2);        (3,0,1).

The first two have a positive even cell preceded by a positive cell,
which no good-pair alignment permits. For (3,0,1), one alignment contains
(3,0) and the other contains (0,1), both bad. These fragments follow
directly from the train formula: through time h its second coordinate
is two; at time h+1 the leading pair is (1,2); afterward the head follows
the background's three phases until the reflected packet returns.
For k=5 the stopping column is at index three, and the first fully
restored head at time h+2 is also the end of the collision. For k>5
the stopping column is farther right. Thus it supplies no extra head
case during this part of the excursion.

During return write H>=1 for the reflected mass and q for the remaining
time to the section. Apart from its first reflected position k-1,
the packet is at floor(q/2), and the background phase is -q modulo
three. Until the packet reaches the first three cells, the pure
background head is already excluded. The only additional cases are:

| Packet position | q | Leading fragment |
| --- | --- | --- |
| 0 | 1 | (3+H,0,1) |
| 1 | 2 | (1,2+H,2) |
| 1 | 3 | (2,2+H,0) |
| 2 | 4, k=5 | (3,0,1+H,1,0) |
| 2 | 4, k>=6 | (3,0,1+H,2,0) |
| 2 | 5 | (1,2,...) |

Every row fails both alignments. In the q=4 rows the first alignment
contains (3,0); the other contains (1,0) or (2,0), respectively.
At the section itself the leading pair is again (H+2,2). This exhausts
one full first-return interval. Closure of the controller lets the same
argument cover the complete cycle. No incoming-schedule assumption or
canonical-orbit enumeration enters this proof.

**Wave corollary.** For W_n(t), the only pair-compatible words are

    W_5(3)=(3,0,2,0,0),
    W_5(5)=(1,3,1,0,0).

All n>=6 are excluded by the theorem with k=n-1, m=1. Checking the
seven phases of W_5 proves the remaining assertion. Both displayed
words require the alignment whose internal pairs start at index one.
Neither is an accepted arrival phase, and its ordinary successor is
incompatible with both alignments. Therefore any such wave appearing
after a balanced prefix in an even canonical state receives an incoming
interaction on the very next sweep, and that arrival leaves the wave
family. There is no complete quiet sweep or successful wave absorption
to skip there.

This is a structural restriction on the whole represented family, not
merely a cost bound on the literal prefix constructor. It leaves open
the post-escape dynamics and different background families. It does
not prove any lower bound on p_n or on unrestricted counting algorithms.

The constant boundary case k=4 in the closed family has m<=2. Its
complete domains contain only 29 source phases: the seven phases at
m=1, and two cycles of lengths seven and fifteen at m=2. Directly
checking these finite words leaves exactly the two displayed W_5
phases, either alone or followed by a singleton. Thus the immediate
incoming contact conclusion holds for **every closed-family packet
phase that can occur in an even sector**, not only for the pure waves.
At that input, prepending the arriving singleton changes its prefix
color to zero, so it cannot be absorbed into another packet-cycle phase,
all of which have color one. This finite base check, together with
the all-k proof, exhausts the stated family.

## 6. Verification and remaining construction

The [fresh audit](wave_arrival_audit.py) and
[saved result](results/wave-arrival-absorption.json) record:

* 15,845 one-arrival phase checks over 95 widths, including 129, 257
  and 503. Exactly 5,345 satisfy the absorption criterion. All wave
  phases are also checked for internal pair compatibility.
* 18,048 explicit three-arrival schedules, checked through their
  supported horizons or first unsupported inputs. Independent replay
  uses 115,488 source sweeps and 1,358,448 gates.
* 8,574 repeated-input packet controls, including 1,128 outside the
  ordinary return promise k>=h+2 and 3,804 with nonzero terminal counts.
  The shorter constructors use 32,644 tail sweeps and 184,910 gates;
  independent growing-width replay uses 45,728 sweeps and 696,268 gates.
* 357,481 phase checks across 9,722 complete first-return intervals,
  verifying the five-cell exclusion at every intermediate phase. The
  constant k=4 boundary is checked on all 29 states, leaving exactly
  the four compatible words listed in the result.

A compact q=10^100+7 paired drive on an eight-cell suffix constructs
the exact endpoint and terminal count with 13 suffix sweeps and 91
gates. An independently traversed suffix cycle has period thirteen
and six terminal visits, certifying the huge-duration count by quotient
and remainder. Neither growing physical background is expanded. Small
full-wave controls check the separate arithmetic formula (4).

The canonical moving-cut controls are reconstructed from their roots;
their membership sweeps are charged separately. The prefix constructor
and full source simulation agree as follows:

| Width | Root phase | Initial left width | Wave width, phase | Supported time | Accepted arrivals | First unsupported tick | Terminal visits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 13 | 3 | 5, 3 | 0 | 0 | 1 | 0 |
| 8 | 21 | 3 | 5, 5 | 0 | 0 | 1 | 0 |
| 29 | 2847 | 23 | 5, 0 | 11 | 2 | 12 | 11 |
| 31 | 1590 | 26 | 5, 0 | 23 | 0 | 24 | 0 |
| 33 | 8945 | 26 | 6, 0 | 23 | 2 | 24 | 23 |
| 35 | 5944 | 25 | 8, 0 | 57 | 0 | 58 | 28 |

In the two growing canonical controls the cut moves left twice, crossing
actual contacts that the quiet-boundary constructor cannot cross. The
incoming times are still found by prefix simulation. The even controls
illustrate immediate escape at both possible wave phases; their general
exclusion follows from the proof, not these examples.

Eight new tests and thirteen dependency tests pass. Twelve source hashes
are saved; preliminary exploratory scans are disclosed separately from
the fresh work totals. Reproduce with:

```sh
python -m unittest test_wave_arrival test_bounded_four_wave test_packet_return_counter
python wave_arrival_audit.py
```

This completes the absorption subtask on its stated input class. The
strong even-sector exclusion closes the hoped-for all-width transfer
through this same packet family, including arbitrary phases and these
incoming-growth rules. Unsupported arrivals need a different state
family, and prefix event times still need a nonliteral constructor.
For a new background proposal, check compatibility with the even
canonical sectors before building its long-time dynamics. No faster
canonical counter or unrestricted counting lower bound is claimed.
