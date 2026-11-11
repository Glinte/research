# An exponential obstruction to a memoryless ECO interface

**Result:** clipping a Catalan state to its first m units of mass gives an
exact, two-choice, one-step quotient. Its root-reachable closure has at
least 2^(m-2) distinct states, reached in just m-1 abstract steps. Therefore
an explicit interface of this kind cannot have subexponential size when
m is a fixed positive fraction of the original width. This is an
unconditional construction-size bound; it assumes nothing about growth
of the canonical period.

The original counting problem remains open. The theorem does not cover
symbolic state sets, history-sensitive interfaces, or canonical restrictions
that prevent the quotient from changing its hidden completion at each step.

The subsequent [fibre-readout theorem](fibre-readout-obstruction.md) realizes
arbitrary decision words using fixed physical completions. It rules out
sublinear-information uniform predictive profiles even with full observed
history, while giving a matching compact evaluator for those short excursions.

## 1. Exact projection and its two successors

For x in C_N and m<=N, let H_i=sum_(j<=i)x_j. Define pi_m(x) by clipping
these prefix masses to m and taking differences, retaining m coordinates:

    sum_(j<=i) pi_m(x)_j = min(m,H_i),  0<=i<m.

This is Catalan: min(m,H_i)>=i+1 for i<m, and its total mass is m.
Equivalently, delete the rightmost Dyck peak N-m times. Each deletion
removes one unit from the last positive coordinate and shortens the
trailing part by one coordinate. Thus this is the existing ECO projection,
expressed without constructing the deleted peaks or their fibre indices.

Let P_m apply only the gates strictly before the last positive coordinate.
Then, for every Catalan completion x of y=pi_m(x),

    pi_m(A_N x) belongs to {A_m y, P_m y}.

The two outputs differ exactly when A_m moves the last occupied position
one cell to the right, the exceptional down edge in the ECO lift.

Here is a direct proof that also covers deletion of more than one peak.
In cumulative masses, a gate updates only H_i. With H_(-1)=0, its rule is

    H_i=H_(i-1):     leave H_i unchanged;
    H_i=H_(i-1)+1:   set H_i to H_(i+1);
    H_i>=H_(i-1)+2:  subtract one from H_i.

Let j be the first index with H_j>=m before the sweep. Before gate j,
clipping commutes with every gate. At gate j, the only possible mismatch
is that H_j>m: subtracting one from the full mass may leave the clipped
value m, whereas the smaller sweep would subtract one from m. This holds
back the last marked unit and gives P_m. If an earlier reset has already
moved all marked mass to the left, the two alternatives coincide. If the
marked unit moves right, its next clipped occupancy is one, and all later
gates again commute with clipping. No third output is possible.
At the last retained coordinate the Catalan bound leaves at most one
marked unit, so the omitted terminal boundary gate adds no further case.

Both alternatives are realized by explicit completions of width m+1:

* Append one to y. Its projected next state is A_m y.
* Add one to y's last positive coordinate and append zero. Its projected
  next state is P_m y.

These are the bottom and top ECO lifts. Appending further ones realizes
the same alternatives at every fixed physical width N>m. Thus the
two-choice relation is the **exact** relation over all completions, not
an interval approximation to the gate.

## 2. Exponentially many states after a linear number of choices

Start at R_m=(m,0,...,0), with m>=2. One ordinary sweep gives

    (m-1,1,0,...,0).

While the state has the form

    (a,b_1,...,b_k,0,...,0),  a>=2, all b_i>=1,

the two abstract operations are particularly simple:

    A: (a,b_1,...,b_k,0,...) -> (a-1,b_1,...,b_k,1,0,...);
    P: (a,b_1,...,b_k,0,...) -> (a-1,b_1,...,b_(k-1),b_k+1,0,...).

The injected unit passes through every positive suffix cell during A.
During P it stops at the last occupied cell. These formulas are exact
gate calculations. There is enough space for an appended one whenever
a>=2, since the total mass is m.

Consequently, after another m-2 choices the reachable endpoints are
exactly

    (1,b_1,...,b_k,0^(m-k-1)),
    where (b_1,...,b_k) is any ordered composition of m-1.

Every part begins with an A step, and every additional unit in that part
is a P step. The m-2 separators between units are chosen independently,
giving **2^(m-2) distinct endpoints**. Their positive prefixes satisfy all
Catalan inequalities. Every root-closed exact graph containing the two
successors must contain all these states.

The [implementation](mass_prefix.py) constructs the path to any supplied
composition in m-1 steps. It need not build the exponential family to
certify the lower bound. At m=128, for example, the bound is 2^126 nodes.

### Retaining the exact physical head does not remove this construction

This explosion is not solely due to clipping a large root head. For N>m,
the exact initial root trajectory satisfies

    A_N^t R_N=(N-t,1^t,0^(N-t-1)),  0<=t<=N-1.

At t=N-m+1 its observed head is m-1 and its mass projection is the seed
(m-1,1,0,...,0). At every subsequent branching step in the construction,
the last occupied projected cell is strictly to the right of the head.
Both explicit completions above therefore have the same head a, and their
successors have the same head a-1. Adding the exact head and the current
time to a memoryless interface does not distinguish the branches.

After m-2 more abstract steps all 2^(m-2) endpoints are at the same time
N-1 and have head one. The actual canonical trajectory is E_N there, so
only the all-one composition is realized by that trajectory. Each other
path has used locally valid completions that are incompatible across time.
An algorithm retaining the known initial trajectory or stronger historical
constraints can exclude them; that information is outside this quotient.

## 3. What method class is excluded

The bound applies to methods which:

1. use the retained ECO/mass projection as the interface state;
2. allow every locally realizable successor without retaining the deleted
   fibre history or another constraint linking successive completions;
3. explicitly build a root-closed catalogue, graph, or transition table
   distinguishing the projected states.

Every such construction has at least 2^(m-2) entries, even with free
successor computation. In particular, a balanced decomposition retaining
m>=alpha*N for a fixed alpha>0 cannot build this interface in exp(o(N))
time or space. This remains true after the exact-root prelude and head/time
refinement above.

This does **not** prove an exponential number of distinct A-cycles, an
exponential canonical period, or a lower bound on all implicit algorithms.
The composition family itself has a short symbolic description. Keeping
only m=o(N) marked units also avoids this particular exponential-in-N
bound, but leaves most of the physical system unresolved.

The earlier [coordinate-prefix abstraction](canonical-period-bounds.md)
proved a large gap in period bounds from an observed prefix of cells.
Here the retained quantity is mass, the relation is the ECO quotient,
and the theorem directly lower-bounds the reachable interface size.
Neither result licenses replacing locally feasible histories by actual
canonical trajectories.

## 4. Verification and next decision

Eight tests compare mass clipping against repeated literal peak deletion;
check 52,362 one-step projections through full width nine; realize both
edges by explicit completions; verify the exceptional-edge condition;
construct every binary-composition endpoint through retained width twelve;
and check the exact-head refinement and sound budget handling.

The [reproducible audit](mass_prefix_audit.py) builds complete closures
through m=11 and compares selected projections of complete canonical laps.
At m=10, the memoryless closure contains 10,264 states in 202 A-cycles.
The audited width-20 and width-30 canonical laps project into only two of
those cycles. This finite comparison motivated the attempt; it is not a
bound on projections of all larger canonical orbits. The lower bound
2^(m-2) comes from the constructive proof, not from extrapolating the census.

The audit also checks one 127-step composition path at m=128 and refuses
to build its full closure against a million-state budget, using the proved
2^126 lower bound before any graph expansion. Complete operation counts
and the sample are in [the raw results](results/mass-prefix-obstruction.json).

Do not build the proposed explicit, memoryless ECO interface as a counting
compiler. A successor must retain temporal compatibility of the deleted
fibres, or represent and manipulate the reachable sets implicitly with a
proved cost bound. The small number of cycles observed in finite canonical
projections does not establish either property.

Run:

```sh
python3 -m unittest -v test_mass_prefix.py
python3 mass_prefix_audit.py > results/mass-prefix-obstruction.json
```
