# Timed contacts split into independent Catalan words

Suppose a prefix of m cells is balanced at an observed time t.
Follow its **isolated** ordinary trajectory starting from those cells.
For a cut k<m, balance at time t+s is the same in this isolated
trajectory and in the full one whenever

    -(m-k) <= s <= 2(m-k).                                      (1)

If balanced, the two k-cell prefixes agree then. This includes
forward times twice as long as a direct cell cone would certify.
It gives exact factorization and polynomial membership algorithms
for two families of erodible states. No orbit membership oracle
is used.

## 1. Autonomy with different bounds in the two directions

Use the [site and rank triangle](cut-time-surface.md), with
M(i,j,s) the indicator that particle j is at site i or earlier at
time t+s. Sites and particles start at zero. For 0<=i<j<m the
indicators for the two trajectories agree throughout

    i+1-m <= s <= 2m-1-i-j.                                    (2)

The exterior column j=m is identically zero for the isolated prefix.
For the full trajectory particle m starts at site m when m is a
proper balanced cut. By unit speed, M(i,m,s)=0 for |s|<=m-1-i,
which supplies exactly the range (2) for that column.

For positive s compare the two trajectories by the
[corner equation](cut-time-surface.md#2-a-two-way-corner-equation).
Use the old time for the right neighbor. Thus the value at (i,j,s)
needs the values at (i,j), (i,j+1), (i+1,j) at time s-1 and
(i,j-1), (i-1,j-1) at time s. All are in their own ranges, with
constant exterior entries as usual. Induction on time, then increasing
rank, proves agreement. For negative s use the newer time for the right
neighbor. The same-time dependency is now (i,j+1), and the rest are
at s+1. Induct in descending time and descending rank.

The contact bit at k is 1-M(k-1,k,s). Substitution gives (1), and
when the cut is balanced its smaller triangle, all in range, gives the
entire k-cell prefix. The empty prefix is automatic.

Both bounds of (2) are sharp already at i=0 for every m>=2 and
1<=j<m. For the negative direction take the m-cell all-one prefix
and append one. At s=-m the isolated head is one and the full head
is m+1, by the root ramp. For the positive direction take the
isolated prefix I^m R_m and again append one. The result is
I^m R_(m+1) by the [root append identity](erodible-power-rank.md).
At s=2m-j the isolated and full heads are j and j+1.

## 2. A product with explicit factors

Specify cuts in decreasing order, each with a time. Start from full
width n at time zero. From (m,t) to (k,u), require (1) with s=u-t.
A final cut zero may be included to choose a time for the last
remaining block. Otherwise use the remaining prefix unchanged.

Consider all initial states satisfying every contact. At a transition
take the actual m-cell prefix at t, evolve it **in isolation** for s
steps, and write the result as

    actual k-cell prefix at u || z,        z in C_(m-k).

This is possible by section 1. The block z need not equal the same
sites of the full state at u, since the autonomy concerns the prefix.
Keep z, and continue from that smaller actual prefix. These blocks
and any remaining prefix are **independent coordinates** on the
states satisfying the contacts. Given arbitrary Catalan choices in
the required widths, reconstruct in reverse order by

    smaller prefix y  ->  A_m^(-s)(y || z).                     (3)

Each intermediate state is Catalan. The resulting full state has
the claimed prefixes at all their times by applying section 1
successively from the top. Hence (3) and the extraction are inverse
bijections. Summing |s| over the steps gives at most 2n, so both
algorithms take O(n²) coordinate work. This strengthens the
[surface count](cut-time-surface.md) by permitting arbitrary independent
restrictions or weights on the isolated blocks.

### Packed blocks certify erodibility

When each z is a packed root and any remaining prefix is a packed
root, (3) uses only ordinary sweeps or their inverses and root
appends. These preserve the [erasure core](eroding-prefix-invariant.md).
An empty start therefore proves erodibility.

To find such a decomposition, tabulate the full history for
-n<=t<=2n. Use nodes (m,t) with m-n<=t<=2(n-m), starting at (n,0).
On a reached node take the actual prefix there. Generate its isolated
images for -m<=s<=2m. At each image find its last occupied site k.
If the value there is m-k then the image ends in R_(m-k). When
(1) holds, mark (k,t+s) reached and record a predecessor. Reaching
zero succeeds. Equivalently, a prefix already equal to R_m at a
reached node succeeds directly. The graph is acyclic by decreasing
width. Section 1 proves that two paths reaching the same node have
the same actual prefix, so no additional history label is needed.

This takes O(n^4) coordinate work on O(n²) nodes. The implementation
records complete successful paths at nodes, which may take O(n³)
storage. Predecessor pointers alone would take O(n²).

The test is sufficient. Already (4,0,0,2,0,0) is erodible but misses
the test, as finite enumeration through width seven verifies.
The test also does not promise canonicality.

## 3. Splitting entirely into singletons

For singleton blocks take times t_n=0,t_(n-1),...,t_1 with

    -1 <= t_(m-1)-t_m <= 2.

This asks for a compatible contact at **every** proper cut.
Equivalently, there is a sampling surface yielding the all-one
state with its contact times satisfying the top constraint at n.
Indeed the time differences allow extension by the
[surface interpolation theorem](cut-time-surface.md#3-count-partial-observations),
and balance everywhere characterizes the all-one state.

For a fixed initial x the successful lists are closed under
coordinatewise minimum and maximum. At each coordinate the chosen
time is one of two successful contact times, and taking either
extremum preserves both difference bounds. Thus a nonempty family
is a finite distributive lattice. Count paths by propagating counts
from t_n=0 through all allowed steps that land on contacts, using
the same history table as before. Prune backwards any reached node
from which cut one cannot be reached. The smallest and largest
surviving times at each cut give complete successful paths, by
the lattice property. This costs O(n²) additions of O(n)-bit
integers. Greedy choice before pruning can fail. For example
(3,1,0,0,1) has a path, but t_4=-1 leaves no choice for t_3.

Let F_n be the resulting family of states. It has the recursion

    F_1={(1)},
    F_n=union over r=-2,-1,0,1 of A_n^r (F_(n-1) || 1).         (4)

Every time list constructs exactly one state, and several lists may
coincide there. On the canonical orbit all phases n-3 through n
are in F_n for n>=2, by the all-one ramp and (4). The phases
-n-1 through -n+2 are also in F_n. Indeed I^(n-1)R_n is the
state obtained by iterating B(u)=I(u||1) from empty n-1 times
and then appending one. These two windows can overlap modulo the
period. There is no bound here on the time between visits.

The [algorithms](cut_time_paths.py) implement splitting, assembly,
packed search, and the lattice count. Run
`python -m unittest test_cut_time_paths` for direct cone comparisons,
random chains, exhaustive singleton time lists through width six,
and comparison with generative packed and singleton searches through
width seven.
