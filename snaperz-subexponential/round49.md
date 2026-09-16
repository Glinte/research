# Round 49: a different ARRIVAL budget — bound treewidth

Date: 2026-09-14.

**Outcome of the authorized test:** [Round 50](round50.md) constructs the
cyclic registers, proves an obstruction to a separated data/clock code,
and rejects two precise wiring templates, including one with persistent
auxiliary memory. No compositional Snaperz encoding was found. The
width-dependent solver and counting lemma below remain applicable if a
different faithful encoding is constructed.

**Recommendation:** the next bounded algorithmic applicability test should
allow polynomially many switches and target small treewidth. This is a
revised ARRIVAL proposal supported by an additional solver theorem. No
Snaperz encoding has been constructed, and its likelihood of success is
unknown. The first unresolved task is faithful interaction between
neighboring cells, including changing mass and persistent memory.

## 1. The additional algorithmic ingredient

Haslebacher's ICALP 2025 paper proves an ARRIVAL decision bound

    2^O(w log^2 N)

on graphs with N vertices and treewidth w. Treewidth refers to the
underlying simple undirected graph. The paper obtains the bound through
small balanced separators and a recursive algorithm for G-ARRIVAL.
Theorem 10 also handles multiple terminals and binary-encoded token
counts; we need only one starting token.

Primary source: [ARRIVAL: Recursive Framework & l1-Contraction](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2025.95),
especially sections 2.1 and 3.3 and Theorem 10 in the
[paper](https://drops.dagstuhl.de/storage/00lipics/lipics-vol334-icalp2025/LIPIcs.ICALP.2025.95/LIPIcs.ICALP.2025.95.pdf).

This theorem was omitted from our previous candidate selection. Round 48
establishes a switch-count lower bound. It does not establish a treewidth
lower bound. Polynomial-size graphs, including quadratic-size graphs,
can satisfy this alternative runtime budget:

    N=n^O(1),   (w+1) log^2 n=o(n).

For example, a faithful encoding with N=poly(n) and w=O(log n) would give
2^O(log^3 n) time. Constant treewidth would give 2^O(log^2 n), which is
quasi-polynomial, not necessarily polynomial.

These are conditional consequences of an encoding and the cited solver.
They are not runtime bounds for any Snaperz implementation in this repo.

## 2. Exact counts preserve the treewidth advantage

Round 47 recovers a marked port's exact count using threshold-decision
queries. Its counter gadget also preserves small treewidth.

**Lemma.** Let G be a terminating switch graph with its two absorbing
destinations included as vertices, of underlying treewidth w. The
threshold graph G_K has

    N+ceil(log2 K) switches,
    treewidth at most max(w+1,2).

Here the treewidth bound applies directly to the graph transformation;
standard stopping preprocessing, if needed for the solver, adds at most
a further constant to the bound.

**Proof.** Begin with a tree decomposition of the original graph. Merge
the old destinations into a new normal sink z by placing z in every bag
and deleting the old destinations from every bag. Every redirected edge
is covered, and the bags of z are connected. Bag sizes increase by at
most one. Keep the old marked edge u--v in the decomposition, where v
means the continuation after sink merging; retaining this edge only
enlarges the graph being decomposed.

For a nonempty counter path c_0,...,c_(k-1), attach a bag {u,v,c_0} to
an old bag containing u and v. Extend it with bags
{v,c_i,c_(i+1)}, and finally {v,c_(k-1),alarm}. These cover every
counter edge: each counter vertex connects to the common continuation
v and to its next carry vertex or the alarm. All vertex occurrences
are connected in the decomposition. Self-loops merely reduce bag sizes.
Each new bag has size at most three. For K=1 there is no counter; add
the bag {u,alarm}. This proves the claim. QED.

For a promised terminating run, any vertex from which neither sink is
reachable is never visited. Such vertices can be removed and their
incoming ports redirected to an absorbing sink. Adding that sink to all
bags costs at most one extra unit of width and leaves the promised run
unchanged. G-ARRIVAL requires only that every nonterminal reach at least
one terminal. A fresh origin terminal with both ports pointing to the
original entry implements one injected token and adds only a leaf.

Thresholds need not exceed N*2^N. Thus each query has O(N) switches,
width O(w+1), and one starting token. A polynomial number of decision
queries recovers all actual port counts in

    2^O((w+1) log^2 N)

time, up to polynomial factors. This is our application of the threshold
lemma and the cited solver. We still do not infer actual run counts from
an arbitrary feasible switching flow returned by that solver.

## 3. The period obstruction alone cannot force large treewidth

There is a concrete check using Round 48's construction. For any mass s,
the fixed-mass graph consists of a path of switches, with additional
edges to the entry and the exit. Bags

    {entry, exit, i, i+1}

along that path form a tree decomposition of width at most three.
Use one smaller bag when there is only one switch. This bound is
independent of s.

Now take s=L_B=lcm(1,...,B). The graph has exactly ceil(log2 L_B)
switches, has recurrent invocation period L_B, and still has treewidth
at most three. Its size is polynomial in B since L_B<=B! and hence
log2 L_B<=B log2 B. The constructor and arithmetic initializer operate
on these polynomial-length integers.

Therefore the divisibility constraint proved in Round 48 is compatible
with constant treewidth and polynomial graph size. This construction
does not implement changing logical mass or writing a neighboring cell;
it only shows why the new algorithmic parameter survives that obstruction.

## 4. The first useful experiment

Seek a concrete register and transaction interface for neighboring cells
with polynomial switch count and provably small treewidth. A necessary
first test uses three cells and executes g_0, then g_1, repeatedly in the
prescribed schedule. The shared middle cell makes each pair's mass change.
Include zero coordinates, the reset branch, and all auxiliary memory.

The deliverable must specify actual cell storage, the token control
paths, and how the second gate reads the first gate's updated shared
cell. The same interface must be attachable to a fourth cell without
rebuilding a joint-state lookup table. Require a symbolic invariant and
a tree decomposition including all memory, control, and interface ports.
For example, local register width O(log B) and gluing bags containing
O(log B) interface vertices would be a useful target. No such interface
is currently known.

Do not count a table for the entire three-cell orbit as compositional
evidence. Do not reinitialize memory between gates, use an external
decoder to choose token routes, assume binary read/write operations,
or deduce graph treewidth from Snaperz's one-dimensional physical layout.
Keeping many wires or global control states across each cut may destroy
the hoped-for width bound.

Even a successful local experiment would still need a uniform all-length
composition theorem, canonical initialization, faithful stopping, and
markers for physical pulses (or period plus the midpoint bit). A full
solver implementation should wait until those encoding requirements have
a plausible construction.

## 5. Why choose this bounded test

The closest prior route is exactly Round 47's ARRIVAL proposal. The new
ingredient is an established width-dependent solver, together with the
proved preservation of width by exact counting and an explicit family
showing that the rotor period obstruction does not force large width.
This changes the permitted representation size; it does not assert that
the missing gate interface is now easy.

The earlier generic separator/grammar proposal lacked a known solver for
its boundary semantics. Here the target semantics and its solver are
defined. The burden is to realize Snaperz in that target model with the
stated graph bounds. That is why this warrants a bounded encoding test,
rather than another unspecified decomposition or a large simulation run.

The persistent-contact theorem remains a better-supported target if the
aim is a positive structural theorem. It still has no demonstrated
implication for subexponential canonical pulse counting, so it should not
be presented as the next algorithmic breakthrough.
