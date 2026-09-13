# Selected arguments for independent review

These are written mathematical arguments from the project, restated here
for review. They have not received independent expert review or been
formalized in Lean. The sibling Lean termination development is a separate
item; see [the audit record](audit.md). Definitions of C_n, A_n and p_n are
in [the problem statement](problem.md).

## 1. Short branch itineraries separate states

Record all n-1 branch labels of each sweep, including zero branches.
For n>=2, two distinct states cannot share 2n-3 complete sweep itineraries.

Let j be their leftmost differing coordinate, and let S_x and S_y be their
respective prefix masses through j. Equal total mass implies j<=n-2;
the two prefix masses differ. Set V=min(S_x,S_y)+j. The prefix condition
and total mass give 1<=V<=2n-3.

Suppose one whole sweep has the same branch labels in both executions.
Gates before j-1 leave the prefix masses through j unchanged and preserve
agreement to the left. If j>0 and gate j-1 resets, the leftmost difference
moves to j-1. The new prefix through that position has exactly the old
mass through j. Later gates cannot affect it, so V decreases by one.

Otherwise the leftmost difference stays at j until gate j. Its differing
left inputs cannot both be zero or both be one, so their common branch
must be the forward branch. It decreases both prefix masses through j by
one. Later gates cannot affect those masses, so V again decreases by one.

After the sweep both states remain Catalan and distinct, since A_n is a
permutation. Thus V is still positive. At most 2n-4 common sweeps are
possible. This proves the claim for all lengths.

### Consequence for ordinary word grammars

A binary straight-line grammar with g concatenation rules has at most
g(q-1) distinct substrings of length q>=2: descend an occurrence in the
derivation tree to the rule at whose child split it crosses. There are
only q-1 crossing offsets at any fixed rule, and repeated instances of
that rule have identical expansions.

For n>=3, let W encode a positive whole-sweep return from R_n to itself, and let
s be its total number of grammar rules. Put b=2n-3 and q=b(n-1). If
p_n>=b, the p_n length-q windows starting at the different sweep phases
of the first root lap in WW all fit and are distinct by separation. A
grammar for WW adds one rule, giving

    p_n <= (s+1)(q-1).

If p_n<b the period is already O(n). Together these cases yield
s=Omega(p_n/n^2). This concerns ordinary binary concatenation grammars
for the ordered branch word, even if supplied for free. It does not
bound arithmetic circuits, stronger parameterized grammars, aggregate
counts, or the intrinsic complexity of n -> T_n. In particular we have
not proved that p_n grows exponentially. The finite n=2 case has p_2=2
and is handled separately; its one-symbol windows do not use this bound.

Repository provenance: Round 42, sections 6–7.

## 2. Common periods of reusable rotor gadgets

Fix a finite graph of alternating binary switches, one entry o, and one
exit. Each call runs one token from entry to exit, retaining all bits.
Assume indefinitely repeated calls terminate from at least one memory.
Let R be the number of entry-reachable switches, and M_(u,v) the number
of ports from u to v, excluding the exit. Then all recurrent boundary
cycles have the same primitive length

    D = lcm of denominators of (2I-M^T)^(-1) e_o,   D<=2^R.

The external input is [Pham's rotor-orbit theorem, Theorem 1 and its
proof](https://arxiv.org/pdf/1403.5875): on a strongly connected directed
multigraph, a recurrent orbit uses every outgoing edge of v the same
number pi_v of times, where pi is the primitive positive integer period
vector. The paper explicitly permits loops and parallel edges.

To apply it, alternation shows that all entry-reachable vertices are
visited infinitely often over repeated calls and must have paths to the
exit. That condition also guarantees termination from every memory.
Discard unreachable vertices and add a deterministic edge from exit to o;
the resulting graph is strongly connected. Its primitive recurrent orbit
contains pi_exit invocation boundaries, so D=pi_exit independently of
the memory cycle. Conservation gives

    (2I-M^T) pi_switches = pi_exit e_o.

The reduced matrix is invertible, and primitivity gives the denominator
formula. There are at most 2^R possible boundary memories. Our next-port
convention and the paper's last-port convention differ by relabelling
rotor phases, which leaves orbit lengths unchanged.

### Consequence for isolated variable-mass pair gates

Suppose one such gadget and a fixed decoder implement every positive
Snaperz pair of each total mass s=2,...,B, with all successive isolated
calls admitted. A logical mass-s pair has primitive period s. Its finite
memory eventually enters a D-cycle, so s divides D. Thus

    lcm(1,...,B) | D,
    R >= ceil(log2 lcm(1,...,B)) >= B-log2(B+1).

For the final inequality, every binomial coefficient binom(B,j) divides
lcm(1,...,B): in Legendre's formula for its p-adic valuation, each summand
is zero or one and vanishes for p^t>B. One coefficient is at least
2^B/(B+1), proving the bound without asymptotic prime estimates.

This allows nonunique encodings and persistent scratch. It requires
isolated repeated calls at one fixed entry/exit with a fixed decoder.
Canonical-only schedules, different entry ports, shared components, and
one-shot computations need not satisfy those hypotheses.

Repository provenance: Round 48, sections 4–5.

## 3. Charge and two control/storage obstructions

In the same reduced graph put L=2I-M^T and K=Z^R/LZ^R. Write e_exit=0.
For next-port bits r define

    C(r) = [sum_v r_v (e_v-e_even(v))].

One token step preserves C(r)+[e_token]. On an even departure the changes
cancel exactly; on an odd departure their sum is minus column v of L.
A complete invocation therefore adds g=[e_o]. Its order is exactly D:
D is the least positive integer for which D*L^(-1)e_o is integral.

### Separate data code and memory clock

Consider indefinite alternating raw-gate calls g_0,g_1 on the canonical
length-three execution. Require a unique complete boundary encoding
E(x,c)=(data(x),clock(c)) on disjoint bit sets, with a fixed graph entry
and exit. Data may encode the whole triple arbitrarily. The ten boundaries
are:

    t:   0   1   2   3   4   5   6   7   8   9
    x: 300 210 210 120 111 201 201 111 120 300
    c:   0   1   0   1   0   1   0   1   0   1

They are distinct and repeat after ten calls, so g has order ten. But the
literal bit vectors satisfy r_1-r_2-r_3+r_8=0, since both data and clock
terms cancel. Charge gives (1-2-3+8)g=4g=0, a contradiction.
Joint data/clock encodings or other varying persistent memory are outside
this theorem. Repository provenance: Round 50, sections 3–4.

### Token position as the clock, with path-register storage

Now use three cyclic path registers of modulus B+1, B>=3. Each has B
switches indexed 0,...,B-1: even ports point left, odd ports point right,
and the two outward endpoint ports have arbitrary destinations. Occupancy
a is encoded by a one bits followed by B-a zero bits. Two alternating
switches q_0,q_1 are visited
exactly once per gate as successive milestones. Include their bits in
memory; there is no additional changing boundary scratch.

All bits in one path register have equal charge delta. At consecutive
vertices, the harmonic relation 2[e_i]=[e_(i-1)]+[e_(i+1)] identifies
successive differences; the endpoint relation does the same for its
external even port. Thus a register's charge is a*delta. This does not
restrict incoming edges into the path.

Cut returns to q_0 into one exit. At sweep k the two milestone bits both
equal k mod 2, while the data follow x_0=300,x_1=210,x_2=111,x_3=201,
x_4=120. Hence the complete memory has period ten and g has order ten.
If H is the sum of the milestone-bit charges, five sweeps give H=5g.
But x_0-x_1+x_2-x_3=0. The same combination of complete charges is
-2H=-2g. Thus 8g=0, again a contradiction. Different storage or
data-dependent scratch is not covered. Repository provenance: Round 52.

These two arguments and the variable-mass bound share the common-period
lemma. They are not three independent complexity lower bounds for Snaperz.

## 4. What the finite search adds

At B=3 the path template with two milestones and one additional scratch
switch has twelve free ports, each choosing among nine endpoints. Scratch
values were unconstrained and preserved during one continuous execution.
All 9^12 wirings fail by the fifth raw gate, the (1,1)->(2,0) reset.
All 60,546 survivors of the first four gates were replayed in Python.
This is a finite computational exclusion of one specified graph family,
not a lower bound for larger controllers or other register representations.

## 5. The surviving conditional algorithmic implication

For a terminating rotor run, redirect a marked edge through a binary
counter that alarms on its Kth traversal and otherwise resumes the old
destination. This costs ceil(log2 K) switches. Binary search up to N*2^N
recovers its exact count using polynomially many decision queries.

To preserve width, merge the normal sinks into z and place z in every
old decomposition bag (width increases by at most one). Attach the counter
path to a bag containing the marked edge endpoints u,v, with bags
{u,v,c_0}, then {v,c_i,c_(i+1)}, and {v,c_last,alarm}. All added bags
have size at most three. For K=1, redirect straight to the alarm and add
the bag {u,alarm}. Standard stopping preprocessing, where needed,
adds at most another constant to width.

Combining this construction with
[Haslebacher's treewidth algorithm](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2025.95)
would give exact marked-edge counts in 2^O((w+1)log^2 N) time up to
polynomial factors. A Snaperz encoding must still be constructed, initialized
from n, detect the physical stopping event, expose the correct count, and
meet N=poly(n), (w+1)log^2 n=o(n). No such encoding is supplied.

Repository provenance: Rounds 47 and 49. The external paper supplies the
decision algorithm; the counter and width arguments are project deductions.
