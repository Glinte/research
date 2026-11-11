# Rotor memory can update an encoded pair but cannot repeatedly report its value

**Results.** There is a fixed rotor graph with O(B) switches that implements
the positive Snaperz pair gate at every conserved pair mass 2<=s<=B.
It matches the earlier Omega(B) lower bound for isolated reusable gates.
This construction has one common exit and an external arithmetic decoder;
it does not expose a branch or mass query to the next gadget.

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
their behavior. It checks the identity on every completed invocation and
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

## 6. What remains outside the obstruction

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

Input-dependent reservoirs of many tokens are another escape: they change
the harmonic input sum in (3). Binary-encoded large token multiplicities
can be inexpensive in Multi-ARRIVAL, so a vertex-only obstruction must not
be asserted for that more general model. Persistent pending tokens are
likewise excluded from the finite interface above.

No exponential growth of the canonical Snaperz period, impossibility of
all scheduled encodings, or impossibility of subexponential counting is
proved. The current progress is an optimal isolated update construction
and an all-size obstruction to composing it through reusable read/branch
ports. They identify a concrete missing operation rather than a larger
wiring search to perform. The original counting objective remains open.
