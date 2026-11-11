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
these rules. The prefix's arrival times still require construction; no
subexponential canonical counter is established.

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
Afterward the wave would be a permanent silent balanced prefix. Thus
on a canonical input with such a decomposition there must be an
unsupported arrival, after at most |u|-1 accepted arrivals. This bounds
the number of successful growth events, not the time spent waiting for
them. It supplies no fast constructor for the prefix deletion times.

## 5. Verification and remaining construction

The tests compare every phase at widths 5--79 with literal prepending
and sweeping, verify the forbidden colors, replay explicit arrival
schedules and compressed paired drives, and check (6) on complete
small suffix domains. The moving-cut checks include canonical inputs
reconstructed from R_29 and R_33, with two genuine incoming contacts
absorbed in each case. A fresh charged audit records the larger finite
controls and source hashes separately.

The formula handles a specific class of incoming interactions. The
next unresolved case is an arrival at an unsupported phase: its
result need not remain a small perturbation of this background.
Neither the supplied-time transducer nor the literal prefix constructor
solves that case or the original canonical period problem. Repeating
the old quiet-suffix census would not resolve these two costs.
