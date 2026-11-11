# Rotor memory can update an encoded pair but cannot repeatedly report its value

**Results.** There is a fixed rotor graph with O(B) switches that implements
the positive Snaperz pair gate at every conserved pair mass 2<=s<=B.
It matches the earlier Omega(B) lower bound for isolated reusable gates.
This construction has one common exit and an external arithmetic decoder;
it does not expose a branch or mass query to the next gadget.

**Later streaming update:** the
[stateless query theorem](streaming-rotor-obstruction.md) gives a different
obstruction using exact order independence. It excludes reusable nonlinear
query primitives with affine or separable input codes, including signed
internal-edge readouts and arbitrary telescoping corrections. It does not
extend the R-switch discrepancy bound below to arbitrary internal costs;
its stronger conclusion uses the universal query-stream promise.

That distinction is essential. A fixed R-switch rotor network that reports
an unchanged logical bit through two exits for H calls requires **R>=H**.
Arbitrary persistent scratch, nonunique codes, and a graph depending on H
are allowed. The actual rotor memories need not be restored between calls.
With at most e wrong answers in each of the two logical runs, R>=H-2e.

Similarly, a variable-mass pair gate with a reset/forward exit label needs

    R >= floor(H/2) - floor(H/3)                           (1)

to support H consecutive isolated calls on both mass-two and mass-three
pairs. No finite network supplies this branch-reporting interface for
indefinitely many calls. This is stronger than an asymptotic size bound,
but has a stronger output requirement than the isolated one-exit gate.

The proof is an application of the standard harmonic rotor-potential
method. Holroyd and Propp's
[Rotor Walks and Markov Chains](https://arxiv.org/abs/0904.4507), Theorem 1
and Proposition 13, treat hitting-frequency discrepancy via such a
potential. The finite binary bound and its register/interface consequences
are derived below. They are not claimed as a new general discrepancy theorem.

## 1. The finite interface

Fix a finite directed graph of R binary alternating switches and absorbing
exit ports. The old bit selects the next outgoing edge and then flips.
One invocation injects a token and stops at an exit. Every rotor bit is
retained. There are no unaccounted pending tokens, external bit rewrites,
or data-dependent changes to the graph between invocations.

Compare two initial rotor memories on the same graph. Both executions
complete H invocations. The sequence of entry ports is the same in the
two runs; it may be any fixed schedule, not necessarily one repeated port.
Even equality of the total entry multiplicities suffices. A datum can be
encoded redundantly, nonuniquely, and jointly with arbitrary scratch.
The specification only requires the requested exit labels, not identical
boundary memories or a unique code for the unchanged datum.

Let S be any selected subset of exits. Write D(H) for the number of tokens
absorbed there. Then for the two executions,

    |D_1(H)-D_0(H)| <= R.                                 (2)

Only the two supplied finite executions must terminate. Unreachable traps
and other initial configurations that fail to terminate do not invalidate
the bound. The graph can have any topology, size, or treewidth.

## 2. An exact potential and the discrepancy budget

Let h(v) be the probability that a fair binary random walk from v
eventually exits in S. Set h=1 on S and h=0 on other exits. Nonabsorbing
closed classes have h=0. Thus 0<=h<=1 and, at every switch v with
successors v_0,v_1,

    h(v) = (h(v_0)+h(v_1))/2.

Set

    alpha_v = h(v)-h(v_0) = (h(v_1)-h(v_0))/2,
    C(r) = sum_v alpha_v r_v,
    V = sum_v |alpha_v| <= R/2.

The range of C over all rotor memories has length exactly V. On an
even-port step, the memory change alpha_v cancels the change in the
token's h-value. On an odd-port step, the memory change -alpha_v also
cancels the token change. Therefore C(r)+h(token) is conserved.

If the entry ports of the H completed invocations are o_1,...,o_H,
telescoping gives the exact identity

    D(H) = sum_j h(o_j) + C(r_initial)-C(r_final).          (3)

Consequently each run differs from its harmonic input sum by at most V.
The input sums agree between the two runs, so their output totals differ
by at most 2V<=R, proving (2). This does not use a recurrent-orbit theorem,
an infinite execution, or a finite-state pigeonhole argument.

For a particular graph, 2V can be much smaller than R and is computable
by rational linear algebra. States with no directed path to S can be
assigned h=0; on the remaining states the Dirichlet system is nonsingular.
The implementation keeps these states in the graph rather than changing
their behavior. It checks the identity on retained completed prefixes and
marks a nonterminating reference run as such.

## 3. Consequences for read ports and errors

For a logical bit b, take S to be the exit labelled one. A correct run
starting with b=0 gives D_0(H)=0, while b=1 gives D_1(H)=H. Equation (2)
gives R>=H. If each run has at most e erroneous labels, their count
difference is at least H-2e. More generally, error budgets e_0,e_1 give
R>=H-e_0-e_1.

The same bound holds for randomized initial encodings in expectation,
provided every sampled encoding completes the prescribed invocations on
the same graph with the same input schedule. If each logical run has
expected at most epsilon*H wrong answers, then

    R >= (1-2 epsilon) H.

No independence between errors is needed. If the whole H-answer run is
correct with probability at least 1-delta for each bit, this implies the
same bound with epsilon=delta. Randomness supplied by later external
rewrites is outside the model.

There is a matching construction within a factor of two. For H=2^k,
take a complete binary routing tree with H leaves, each leaf itself a
switch leading to exits zero and one. It has 2H-1 switches. Initialize all
leaf bits to b and all internal bits to zero. The first H tokens entering
the root each reach a different leaf, so all H outputs equal b. Each leaf
is then flipped and the next H outputs are wrong. Induction on the tree
height proves the distinct-leaf schedule. For general H, use the next
power of two and obtain fewer than 4H switches.

If a fixed logical decoder must also retain the original bit at every
boundary, append one unreachable switch containing b and decode that bit.
It stays unchanged while the leaf copies supply the finite output budget.
This uses 2H switches for H a power of two. Without that extra label, the
leaf copies alone do not preserve a fixed decoder through the Hth boundary:
their final memory equals the other bit's initial memory. Indefinite reuse
is not supplied. The construction shows that the linear memory dependence
is substantive, rather than an artifact of a weak proof.

## 4. A branch-reporting Snaperz gate cannot be reused indefinitely

On positive pairs of mass s the gate decrements a until a=1, then resets
to (s,0). Start at (s,0). There are exactly floor(H/s) reset events in
H calls. A faithful exit-labelled implementation on the same graph for
s=2 and s=3 therefore has

    D_2(H)=floor(H/2),       D_3(H)=floor(H/3).

Equation (2) proves (1). In particular at H=6m it needs R>=m; indefinitely
reusable reporting is impossible for every finite R. With at most e_s
incorrect branch labels in each mass-s run, subtract e_2+e_3 from this
lower bound. The asymptotic linear conclusion persists for error fractions
less than 1/12 in each run.

Both isolated pair cycles can even be placed in width-three canonical
states: (3,0,0),(2,1,0),(1,2,0) for s=3, and
(2,0,1),(1,1,1) for s=2. All five states lie on the canonical sweep cycle.
This does not make the isolated schedules canonical sweep schedules.
It shows only that promising membership of the individual states cannot
repair a primitive required to support these repeated isolated calls.

This excludes reusable components that return a branch label for a
controller to consume, including components with much more scratch than
the failed path-register templates. It does not establish that every
Snaperz reduction must expose such ports.

## 5. Matching the older size lower bound without a reporting port

Let D=lcm(1,...,B). Use the proved fixed-mass rotor construction from
[Round 48](round48.md) at mass D. It has ceil(log2 D)=O(B) reachable
switches and a signed rotor potential P that increases by one modulo D
per invocation. Append ceil(log2(B-1)) unused switches storing s-2. Give
both ports of these label switches the common exit; they are not reachable
from the invocation entry and their bits remain unchanged.

The external decoder is

    s = 2 + label,
    a = 1 + ((-P) mod s),       b = s-a.

Admit every core memory with a label in 0,...,B-2. Because s divides D,
every invocation increases P modulo s by one, giving exactly the positive
Snaperz pair gate. To initialize (a,b), use the fixed-mass-D initializer
for (a,D-a) and write s-2 into the label bits. This takes polynomial work
in B and no orbit enumeration. The known elementary lcm bound makes the
entire encoded graph and coefficients polynomial in B.

The [earlier common-period argument](round48.md#5-variable-mass-lower-bound)
requires at least ceil(log2 D) entry-reachable switches for precisely this
nonunique, one-exit interface. The new core attains that reachable-switch
bound, with O(log B) extra static label bits. A quadratic collection of
such cores is therefore within the updated ARRIVAL size budget.

It still is **not a compositional reduction**. The label records conserved
isolated pair mass. A neighboring Snaperz gate changes that mass and must
also update the phase code consistently. No shared-occupancy write protocol
is supplied. The arithmetic decoder is an external mathematical function;
it cannot be treated as a free rotor read operation. Sections 3--4 rule out
the indicated reusable port implementations of such a read.

## 6. Complementary reservoirs cannot cheaply amplify nonlinear answers

Large token counts deserve a separate test because Multi-ARRIVAL encodes
them in binary. Consider a fixed R-switch graph initialized with a
nonnegative token vector u(x) that is **affine in the logical input** x.
Its coefficients can have either sign provided every admitted u(x) is
nonnegative. This includes constant reservoirs and complementary or
dual-rail encodings such as Q*x and Q*(1-x). The graph may depend on Q.
All tokens are routed to exits; read a selected exit total D(x).

The initial rotor memory can be fixed or can depend arbitrarily on x.
The potential identity for a completed batch is

    D(x) = h dot u(x) + C(r_initial(x))-C(r_final(x)).

Take any affine relation among logical inputs: coefficients c_j satisfy
sum c_j=0 and sum c_j x_j=0. The harmonic input terms cancel. Writing
||c||_1=sum |c_j|, one obtains

    |sum_j c_j D(x_j)| <= R ||c||_1 / 2                 (arbitrary initialization),
    |sum_j c_j D(x_j)| <= R ||c||_1 / 4                 (fixed initialization).

For the first inequality, each potential difference has absolute value
at most V<=R/2. For the second, the common initial potential cancels;
the sum of the positive coefficients is ||c||_1/2, and final potentials
range over an interval of length V. This proof does not use monotonicity
of the input encoding or the order in which tokens are processed.

**Amplified AND.** At inputs (0,0),(1,0),(0,1),(1,1), use coefficients
(1,-1,-1,1). Producing exactly Q output tokens for AND=1 and none for
AND=0 gives contrast Q. It requires R>=ceil(Q/2), even with arbitrary
input-dependent initial rotor bits; fixed initialization requires R>=Q.
An ordinary unamplified AND is allowed: one switch with waste then signal
as its two ports outputs floor((x+y)/2) on two binary inputs.

**Amplified Snaperz output.** The positive pairs (1,1),(2,1),(3,1)
have left outputs 2,1,2. Their second difference, with coefficients
(1,-2,1), is two. A literal output encoding of Q times the left
occupancy therefore requires R>=Q with arbitrary initialization and
R>=2Q with fixed initialization. These pairs have masses at most four.
If the zero branch is also included, the pairs (0,1),(1,1),(2,1) have
left outputs 0,2,1, giving the stronger respective bounds ceil(3Q/2)
and 3Q at maximum mass three.

**Canonical-only full sweeps, at every width.** For n>=3, the three
explicit states

    R=(n,0,...,0),   U=(n-1,1,0,...,0),   V=(1,n-1,0,...,0)

are all canonical: A(R)=U and A(V)=R. They obey

    (n-2)R - (n-1)U + V = 0,

and the coefficients sum to zero. Their heads after one sweep are
n-1,n-2,n, respectively. The same output contrast is therefore n,
while the coefficient norm is 2(n-1). A full-sweep implementation correct
only on canonical phases, with affine token encoding of occupancies and
literal head output Q*(A(x))_0, must have

    R_switches >= ceil(n Q/(n-1))           (arbitrary initial rotor memory),
    R_switches >= ceil(2 n Q/(n-1))         (fixed initial rotor memory).

This all-width witness removes any need for noncanonical inputs or
isolated gate schedules in the amplification obstruction. It still
requires an amplified sweep-output interface; a one-shot scalar counter
initialized only at the root is not such an interface.

Thus replacing reusable read ports by Q precomputed output copies does
not give a small rotor implementation through this affine token interface.
Already for Q=2^n, these gates themselves need exponentially many
switches even though the token counts have O(n)-bit descriptions. The
claim is conditional on that signal amplification requirement, not on an
unproved exponential Snaperz period. Error in output counts can be
included by subtracting sum_j |c_j| e_j from the target contrast, where
e_j bounds the absolute output error on witness j.

This does not exclude unamplified gates, nonlinear token encodings,
arbitrary arithmetic output decoding, or a global construction that
never materializes amplified local answers.

## 7. What remains outside the obstruction

The result leaves open a jointly scheduled encoding whose controller and
data do not use this reusable interface, or a construction tailored to
the actual canonical trace without the isolated-call promise. Changing
entry choices based on previous outputs changes the harmonic input term;
an external controller doing that must be implemented and charged, rather
than silently treated as a rotor operation.

The output restriction also matters. The bound concerns absorbing exit
labels. Arbitrary internal edge-use counts have unbounded hitting-time
potentials and do not inherit the R bound. Consequently the existing
marked-edge threshold reduction is not contradicted.

Arbitrary input-dependent reservoirs change the harmonic input sum in
(3). Section 6 limits affine encodings that must amplify nonlinear
answers; it does not rule out all uses of binary-encoded large token
multiplicities in Multi-ARRIVAL. Persistent pending tokens are excluded
from the repeated-invocation interface of sections 1--4; section 6 instead
concerns complete batch stabilization.

No exponential growth of the canonical Snaperz period, impossibility of
all scheduled encodings, or impossibility of subexponential counting is
proved. The current progress is an optimal isolated update construction,
an all-size obstruction to reusable read/branch ports, and a linear
size requirement for amplified nonlinear outputs under affine token
encodings. They identify concrete missing operations rather than a larger
wiring search to perform. The original counting objective remains open.

## 8. Reproducible audit

The [implementation](rotor_readout_obstruction.py) constructs exact
rational harmonic certificates, keeps traps intact, and reports capped
or nonterminating reference runs separately. It implements both positive
controls: the finite read tree with a retained logical label, and the
universal isolated mass gate. The [saved audit](results/rotor-readout-obstruction.json)
records all source hashes and separate construction, routing, decoding,
and reference-check work.

The exhaustive graph audit covers all **15,890** labelled binary switch
graphs through three switches, with two exits, including loops, duplicate
ports, and traps. It checks **126,042** initial memories, **942,744**
completed invocations, and **2,561,000** rotor steps. Different initial
memories use the same cyclic entry schedule. Each run's longest completed
prefix satisfies the exact potential identity; comparisons use prefixes with
equal completed input multiplicities. A subsequent nonterminating call
does not get mistaken for a completed one. These finite checks audit the
code; the proof covers arbitrary graph size and horizon.

The finite read controls reach H=64, saturating the graph-specific count
spread bound 2V=H. The extra unchanged label switch preserves a fixed
logical decoder. The second H-answer epoch returns the opposite labels,
confirming that this construction supplies a finite budget.

The mass construction is checked through B=256:

| Maximum pair mass B | Reachable clock switches | Static label bits | Total switches |
| ---: | ---: | ---: | ---: |
| 8 | 10 | 3 | 13 |
| 16 | 20 | 4 | 24 |
| 32 | 48 | 5 | 53 |
| 64 | 90 | 6 | 96 |
| 128 | 184 | 7 | 191 |
| 256 | 363 | 8 | 371 |

The audit checks 5,842 isolated invocations using 15,685 rotor steps.
Independent rational recurrent-period calculations agree with D through
B=16; larger cases rely on the proved core invariant. Unit tests also
check every admitted core memory through B=7. No neighboring gate update
is performed or claimed.

Affine-contrast certificates are supplied for AND and both Snaperz
witnesses through amplification Q=2^256, without expanding those token
counts. A separate two-switch exhaustive test verifies the inequalities
on complementary input encodings, including adversarial choices of
initial rotor memory for each input. An ordinary one-switch AND is a
positive control, preventing a false claim that every nonlinear gate is
impossible.

The canonical-only sweep witness is checked at widths 3,4,16,64,256
with amplification one and 2^n. Its membership identities use just three
reference sweeps at each width, **15 sweeps total**, rather than any
canonical lap. Unit tests also check these identities through width 1000.
The all-width result follows from the explicit three-state formulas.

All **407 related tests** pass with warnings treated as errors, including
the nine new focused tests and the fixed-mass, period, register, scheduled
charge, token-position, and threshold-counting suites. All seven source
hashes in the regenerated audit match.

```sh
python3 rotor_readout_audit.py results/rotor-readout-obstruction.json
python3 -m unittest -q test_rotor_readout_obstruction
```
