# Focused literature comparison

Checked 14 September 2026. This is a targeted recognition search using
primary papers and author/institutional pages, not a comprehensive novelty
survey. Searches under “Snaperz” did not establish a published identification.
Absence of a search hit does not establish that the dynamics is new.

## Closest definition: whirling, with a specific mismatch

[Joseph, Propp and Roby, *Whirling injections, surjections, and other
functions between finite sets*](https://dmtcs.episciences.org/17067)
(DMTCS, 2025; arXiv preprint first posted in 2017) defines local whirling
by advancing one coordinate cyclically until the function is again in the
chosen family. Definition 2.3 and Remark 2.8 describe the operation and
its inverse. The paper studies, among other families, injections,
surjections, and restricted-growth words.

**Our comparison, not a claim in that paper:** in cumulative coordinates
the admissible fibre for s_i is

    max(i,s_(i-1)) <= s_i <= s_(i+1).

Inverse whirling on this fibre cycles through every admissible value.
Snaperz instead fixes s_i=s_(i-1), when that value is legal, and cycles
the positive differences. These are different local cycle structures.
For x=(2,0,1), cumulative coordinates are (0,2,2,3). Gate G_1 fixes x,
while inverse whirling at s_2 takes it to (2,1,0). Both are Catalan.

The standalone checker verifies the coordinate conversion on every gate
of every state through n=8 and checks this mismatch. This excludes the
literal identification in these coordinates. It leaves open a different
encoding, a lift, a section, or a modified whirling theory. Asking whether
this precise variant is known is a concrete recognition question.

## Winching and winching with zeros

[Haddadan, *Some Instances of Homomesy Among Ideals of Posets*](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v28i1p60/pdf/)
(Electronic Journal of Combinatorics 28(1), P1.60, 2021) defines winching
on strictly increasing tuples (Definition 3.1), and variants with lower
bounds and zeros (Definitions 3.2–3.3). Theorems 3.1 and 3.3 give finite
order bounds for their respective actions. The allowed repetitions and
coordinate rules differ from our cumulative Catalan sequences.

No map between the precise state spaces and updates has been supplied.
“Winching with zeros” must not be identified with Snaperz merely because
both rules involve zeros. A proposed equivariant bijection must match
the full cycle data, including the 6,5,3 cycles at n=4.

## Catalan sweep and zeta maps

[Thomas and Williams, *Sweeping up Zeta*](https://arxiv.org/abs/1512.01483)
(Selecta Mathematica 24, 2003–2034, 2018) proves bijectivity of modular
sweep maps through equitable partitions and derives bijectivity of the
general sweep maps and rational Dyck-path zeta map. The paper's sweep
maps sort weighted steps. That terminology does not identify them with
the adjacent-pair scan A_n used here.

An inverse for a bijection does not by itself compute its iterates or
canonical period quickly. We have not constructed a conjugacy to a sweep
or zeta map. Recognition of one would require explicit formulas and
compatible cycle data before importing an algorithmic consequence.

## Promotion and rowmotion

[Striker and Williams, *Promotion and rowmotion*](https://www.sciencedirect.com/science/article/pii/S0195669812000972)
(European Journal of Combinatorics 33, 1919–1942, 2012) develops
equivariant relationships using toggle groups and suitable posets.
These are natural comparison tools for compositions of local bijections.

The project ledger reports failed simple promotion/rowmotion analogies.
This packet does not elevate those experiments to an exclusion of all
rowmotion representations. No specific poset and equivariant map have
been found here. In particular a theorem for one familiar Catalan action
cannot transfer just from equality of state-space cardinalities.

## Rotor routing: an actual dependency

[Pham, *Orbits of rotor-router operation and stationary distribution of
random walks on directed graphs*](https://arxiv.org/abs/1403.5875)
(Advances in Applied Mathematics 70, 2015) proves the common size of
recurrent rotor orbits on a strongly connected digraph and gives its
period formula. The proof also gives per-vertex traversal counts; loops
and multiedges are allowed. This theorem is genuinely used in the
[common-period argument](proofs.md), after checking strong connectivity
of the graph obtained by returning the exit to the entry.

The invocation-period formula and its consequences for encodings are
project deductions. They do not identify the Snaperz map itself as a
rotor walk, and the encoding obstructions should not be presented as
independent of that one external theorem.

## ARRIVAL: a conditional algorithm, not a completed reduction

[Haslebacher, *ARRIVAL: Recursive Framework & l1-Contraction*](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2025.95)
(ICALP 2025, paper 95) gives time 2^O(w log^2 N) for N-vertex graphs
of treewidth w. Sections 2–3 specify the generalized arrival problem
and the recursive algorithm. The [HTML version](https://drops.dagstuhl.de/storage/00lipics/lipics-vol334-icalp2025/html/LIPIcs.ICALP.2025.95/LIPIcs.ICALP.2025.95.html)
also records the stopping assumptions and why polynomial query bounds
for contraction problems need not give polynomial running time.

The project's exact-count threshold construction is described in the
appendix. The missing Snaperz encoding remains essential. A polynomial
number of graph vertices alone is not sufficient for the desired bound:
the width and the cost of constructing and initializing the graph matter.

## What this search establishes

It identifies relevant specialists and one exact mismatch with an obvious
local-dynamics identification. It does not establish a new mathematical
problem, a frontier-hardness classification, a known solution, or a complete
reduction to a studied system. The best next evidence would be a specialist's
recognition of the exact update rule, a verified conjugacy, or a correction
to a specific proof. No probability of success is inferred from these sources.
