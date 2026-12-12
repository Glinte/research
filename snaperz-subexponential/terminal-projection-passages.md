# Packed projections forced by a strict passage

Consider a fresh [passage table](peak-gap-passage.md) counting a
packed lap of width n at cut m, with 1 <= m < n. Write p_j for the
zero-based site of particle j and h(y) = j-1-p_j(y) for the deficit
of a width-j row. For each distinct passage key (y,s) of width j,

* some phase x on the actual width-n packed orbit has first j+s
  particles equal to the lift L_s(y), after padding to width j+s,
* h(y) >= ceil((m-j)/2).

These claims concern the forward passage recursion. They do not
assume that auxiliary queries of an inverse matching algorithm
occur on the packed orbit.

## Proof

Unfold the finite recursion, duplicating cached calls. The top
rank-m arc follows the physical projection until its endpoint by
the [release rule](peak-gap-release.md). Each passage query in an
arc of width r starts at an actual lift of width r. It accounts for
a consecutive interval of that arc, ending at the next strict rise
of its final particle. Inside the passage, the lower arc again
follows the physical projection through its endpoint. The later
same-width queries start at lifts and partition the remaining
interval. Induction therefore gives the projection claim, including
the one-tick queries.

Every passage launched by an arc begins strictly inside it. The
initial falls and one or two rises have already occurred, and the
passage itself still needs at least one tick. All its same-width
descendants also start strictly inside that enclosing arc. At each
such entry the final particle of rank r lies strictly to the left
of its site at arc opening. An F arc has no interior calls.

A lift preserves deficit exactly, since both width and final site
increase by s. Hence every passage on the next smaller width has
deficit at least one greater than that of the enclosing arc at
opening. This includes the same-width descendants just described,
even if their deficits decrease relative to each other. When a
passage opens a new lower arc, its own deficit is the opening
deficit. Starting at nonnegative deficit and dropping at most two
ranks per nested arc proves the second claim.

## Consequences

Let W_j count distinct width-j projections y on the packed orbit
satisfying the deficit bound and the lift condition for at least
one allowed stride with j+s <= m. Then the distinct passage count
D satisfies

    D <= 2 sum_(j<m) W_j.

Put d = ceil((m-j)/2). There are no keys for 3j < m+2. Otherwise

    W_j <= (d+2)/(j+1) binom(2j-d-1,j).

Indeed write each occupancy a as a up steps followed by one down
step. The Catalan walk must end with at least d+1 down steps.
Removing those steps gives precisely the nonnegative prefixes of
length 2j-d-1 with j up steps. Reflection subtracts
binom(2j-d-1,j+1) from binom(2j-d-1,j), proving the bound.
Compared with the width-j Catalan count the ratio is at most
(d+2) 2^(-d-1), by cancelling successive binomial factors.

For k = n-m = o(n), let W_m count distinct lower projections at
rank-m releases. Each such projection has at most binom(n+k-1,k)
upper completions, by distributing k particles among n sites. This
factor and the binary power table bound poly(n) 4^k are both
subexponential. Thus a uniform log(1+W_j) = o(n) for j <= m would
suffice for subexponential work. The deficit estimate alone still
allows exponential counts near m, and does not bound W_m.

A direct check through n=22 at every proper cut found both
conditions on all 1557 passage entries, counting separately by cut.
The check compared lifts against the set of projections of literal
sweep phases over a full packed lap.
