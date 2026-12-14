# Every native Catalan cycle with piles at most five has period dividing 180

Use an arbitrary nonempty Catalan row of width m in one
of the [native sectors](support-alphabet.md#two-ticks-at-even-width)
and either direction of the sweep. No erodibility or height
restriction is required.

**Theorem.** A run of \(214m+181\) consecutive rows in which
all occupancies are at most five forces the **entire cycle**
to have that bound and primitive period dividing **180**.
For occupancies at most four, a run of \(18m+13\) rows
forces the same bound on the cycle and period dividing **12**.

Both period bounds are attained. The words
\[
  11310200,\qquad
  11310200\,13040033023102021100000000
\]
have primitive periods 12 and 180 respectively, by direct
sweeps. The larger one has width 34.

## Consequences for isolated queries

For a [clipped strip](rank-strip-queries.md), twelve sweeps
suffice to recognize the permanent cap-four class. Use 180
sweeps for cap five. Require a return, and check the bound
on every row up to it. On success answer arbitrary horizons
and first hits directly by the recorded phases. These checks
cost \(O(m)\) coordinate operations and arithmetic on the
given clock.

Any other native strip of width m must have a pile of at
least six in **every** \(214m+181\) consecutive rows if
the cap-five test failed. The left c ranks within an even
packed free gap also give an isolated native strip after
padding with zeros. Its rows are distinct before the closing
advance. Thus every \(214c+181\) rows of that gap require
a pile of at least six on those left ranks. The test for
cap four gives a pile of at least five in every \(18c+13\)
rows. This leaves open growth on queries with frequent
large piles.

## Proof by time graphs

We give a finite certificate for a cap B, a lag p and a trim
s per side, either \((4,12,9)\) or \((5,180,107)\). On the
given rows in **inverse** order a site with occupancies
\(a,b,c\) at its left neighbor, itself and its right neighbor
updates to
\[
 U(a,b,c)=
 \begin{cases}
  1-[a>0]+b[c>0],& b>0,\\
  \max(0,a-1),& b=0 .
 \end{cases}
\]
Say a pair is allowed if of the form \((0,\text{even})\)
or \((\text{odd},\text{odd})\).

Build time graphs in increasing spatial order. At the current
site a vertex carries \((q,a,b)\). The parity q is that
of the site plus inverse time up to an overall phase.
At \(q=0\) the pair \((a,b)\) must be allowed.
All occupancies are in \(0,\ldots,B\). Start at the first
site with \(a=0\), \(b>0\), joining all vertices of opposite
parities.

**Extension.** Given a graph G, add one site on the right.
A new vertex \((u,c)\) at old vertex u with label \((q,a,b)\)
carries \((1-q,b,c)\), requiring the pair \((b,c)\) when
\(q=1\). Use all edges
\[
          (u,c)\to(v,d)
             \quad\text{where } u\to v\text{ in G and the
                      last field of v is }U(a,b,c).
\]
An actual time path acquires just the additional column c.

**Closure.** At the actual last site restrict to \(b\le1\)
and require \((b,0)\) if \(q=1\). Keep only transitions
for which the next b is \(U(a,b,0)\). This uses the
Catalan terminal bound and the exterior zero.

### Keeping one cyclic component for a long path

In each extension, split the raw graph into strongly
connected components. A cyclic component means one
containing a directed cycle. All other components are
singletons since q alternates. For every cyclic component
keep its graph of internal transitions, merging vertices
only with equal full label and equal sets of successor
classes, as in the [column certificate](rank-native-columns.md#certificate).
Record the projection map. Any internal path projects to
a path in this next graph. Repeat from each previously
unseen graph.

For every expansion and closure check the following on
the acyclic graph of components.

* A time path can traverse at most one cyclic component.
* A path through only singleton components has length
  at most s, counting vertices.

There is **one exception** to the first check at cap five,
on extending a graph of size 449. Here include two more
sites in the same verification, doing **no** merging or
deletion between the three extensions. The resulting raw
graph of size 20,628 passes both checks with singleton
length at most 51. These extra columns exist even near
the terminal end, since one can pad the trajectory with
two zeros. A terminal pile at most one gives zero rightward
current into this padding, and native pairing persists.
Projecting the cyclic component of this deeper graph
back to the first raw extension keeps every edge on a
cycle, so all of it lies within a single cyclic component
there. Continue with the usual one-site extension.

It follows that discarding s rows at each end suffices
to place the remaining path inside a single cyclic
component at every step. Pay for \(m-1\) extensions and
one closure. Any starting interval of at least \(2sm+p+1\)
rows leaves at least \(p+1\) rows with a consistent chain
of projected paths from the first site to the last.

### Propagating the p-step test back to every site

Checking the terminal graph alone would only control its
visible last pile. Instead associate a set \(D_G\) of
vertex pairs to each graph G. Initialize with all pairs
joined by **exactly p transitions** within one cyclic
component of the closure of G.

For each extension of G, cyclic component A of the raw
extension, and vertex projection \(\pi:A\to G'\), take
every p-step path in A from \((u,c)\) to \((v,d)\).
Apply the implication
\[
   \big(\pi(u,c),\pi(v,d)\big)\in D_{G'}
                        \quad\Longrightarrow\quad
                      (u,v)\in D_G .
\]
Iterate to exhaustion. By induction backwards in space,
any two dates p apart in the common remaining interval
give a pair in \(D_G\) at **every** site. The certificate
checks that the b fields agree on every pair in these sets.
Thus the whole row repeats. Invertibility propagates the
period and cap to the entire orbit.

## A prefix with unrestricted sites on the right

The same calculation gives a local conclusion when only a
prefix respects the cap. Number sites from zero. At a target
site j assume the cap holds from the head through the indicated
site inclusive, throughout a time interval. Trim the given
number of rows at **each** end of the interval. Within what
remains, the pile at j agrees at every pair of times the
specified lag apart.

| Cap | Last site required | Rows trimmed per end | Lag |
|---:|---:|---:|---:|
| 4 | \(j+3\) | \(9(j+3)\) | 12 |
| 5 | \(j+12\) | \(107(j+10)\) | 180 |

Use the extension graphs above with no closure at the right
end. Take \(d=3\) extensions beyond j at cap four and \(d=10\)
at cap five. In the latter case the two remaining sites supply
the lookahead for the exceptional graph of size 449.
The \(j+d\) extensions from the head cost at most \(s(j+d)\)
rows per end, exactly as in the cyclic component argument.

Start with all pairs allowed in each graph at the right end.
Apply the displayed implication backwards d times, using a fresh
empty set at each step and retaining only pairs obtained in that
step. This includes every possible pair at distance p at site j
because any actual path in the trimmed interval supplied all d
extensions. Across the graphs the calculation retains 126 pairs
at cap four and 2,356 at cap five. In both cases the two pile
values agree on every retained pair. This needs no assumption
on the piles beyond the listed prefix and gives no claim of
periodicity there.

## Reproduction

The [program](rank_native_cap.py) uses bit sets to compute
all pairs reachable in p steps. The counts below include
every graph reached from the head, independently of m.

| Cap | Graphs | Largest | Implications | Initial pairs | Final pairs |
|--:|--:|--:|--:|--:|--:|
| 4 | 12 | 44 | 1,948 | 62 | 126 |
| 5 | 41 | 1,257 | 369,809 | 926 | 2,356 |

    python3 rank_native_cap.py
    python3 -m unittest test_rank_native_cap

Use Python with assertions enabled. The [checks](test_rank_native_cap.py)
also compare the local rule to a direct inverse sweep,
verify both sharp examples and check the period and run
bounds against native Catalan cycles through width twelve.
