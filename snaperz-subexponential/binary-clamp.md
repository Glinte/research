# Extremal boundary bits on the binary tape

Consider any packed width \(n\ge1\), including odd n. Retain the first
\(B=n+s\) bits of the [binary Fredkin sweep](facilitated-sweep.md),
starting at \(1^n0^s\). Each step appends one chosen bit at site B,
applies a left-to-right sweep, then drops the final bit. Sites start
at zero. Every longer tape yields such a run since later gates cannot
change these B outputs.

Let \(T_B\) be the earliest **positive** time when the first n bits
are all ones. Write \(H(R_s)\) for the time to erase the packed s-cell
row, \(H(O_s)\) for the corresponding time from s singleton cells,
and \(p_n\) for the ordinary packed period.

\[
 T_{n+s} =
 \begin{cases}
  1 & s=0,\\
  n-s+H(R_s) & 1\le s\le n,\\
  p_n & s>n.
 \end{cases}
\]

The constant supply of ones attains all the minima. In particular
the largest proper cut gives \(H(R_n)\) for **either** parity of n.
For even n this recovers the [paired bounds](paired-erasure-bound.md)
at the same extension s for \(s\ge1\). Indeed
\(H(R_s)-s=H(O_{s-1})-1\) for \(s\ge2\), and the
[paired clock identity](paired-erasure-clocks.md) gives
\(H(O_{2d})=H(O_{2d+1})\) for \(d\ge1\).

## The common prefix through the last zero

Start the all-ones supply and a competitor at any common B-bit word.
At every time the two words agree through the last zero of the
all-ones run. Thus the latter dominates the competitor bit by bit,
even with adaptive supplies. The same choice simultaneously minimizes
the time to fill any specified subset.

To prove this use the [four-state transducer](binary-sweep-transducer.md).
Run it on the common prefix through the last zero of the all-ones
run, or the empty prefix if no zero remains. Its raw output is
common and no longer than the prefix. All further inputs of the
all-ones run are ones. On a one every state emits the empty word or
a one. The terminal output cannot reach the first B sites since
the raw output lags by at most one bit after B+1 inputs. Hence every
zero in the new clamped word is already in the common raw output.
This proves the induction. In particular the clamped trajectory is
the projection of the infinite sweep started at \(1^n0^s1^\infty\),
since that infinite suffix stays all ones.

## The initial wave

For \(2\le s\le n\), omit the infinite suffix of ones. The word at
time t ends at its last zero and equals

\[
 \begin{cases}
  1^{n-t}(01)^t0^{s-t} & 0\le t\le s-2,\\
  1^{n-t-1}(10)^{s-1} & s-1\le t\le n-1 .
 \end{cases}
\]

For the first line the initial run has at least two ones. Reading it
and the following \((01)^t\) emits \(1^{n-t-1}(01)^t\) and ends
in state S. The next two zeros emit 01 and enter R. If any zeros
remain they restore the delayed zero and emit themselves. Otherwise
the tail of ones absorbs the delay, giving the second line at \(s-1\).
In the second line before \(n-1\) the first run again contains at least
two ones. Each 01 after the run copies itself in S and the final zero
emits zero, removing one leading one per sweep after trimming.

At \(n-1\) the word is \((10)^{s-1}=W(O_{s-1})\). By the
[eroding-prefix identity](eroding-prefix-invariant.md) all subsequent
trimmed words are \(W(G^j O_{s-1})\), where G sweeps and deletes a
final singleton when present. None can start with n ones until
empty, since they have at most \(s-1<n\) ones. This gives
\(T_{n+s}=n-1+H(O_{s-1})\), as claimed. For \(s=1\) the trimmed word
is \(1^{n-t}0\) through \(t=n-1\), then empty. For \(s=0\) the
entire tape is full already.

If \(s>n\), the ordinary Dyck sweep keeps all n ones in sites
0 through \(2n-2\). The only possible gate importing the supplied
bit has control at \(B-2\ge2n-1\). This control stays zero, since
all earlier gates give the ordinary trajectory there and none can
move a mark beyond the Dyck bound at the end of the sweep.
Therefore the finite run is closed. Filling its first n bits
is exactly a return.

## Enforcing the available mass

One cheap constraint is to supply zero whenever the retained word
already has n ones. Let \(C_B\) be the earliest positive return under
this constraint. The retained mass never exceeds n, so returning forces
the full word \(1^n0^s\). Projection of any longer admissible run
remains admissible, giving

\[
 T_B\le C_B\le C_{B+1}\le p_n,\qquad C_{2n-1}=p_n .
\]

At \(2n-1\) all n ordinary marks are present at every time, so every
input is forced. For \(0\le s\le n-2\) there is a stronger bound

\[
 C_{n+s}\ \ge\ n-1+H(O_{s+1}) = T_{n+s+2}.
\]

Indeed the ordinary ramp has its last mark at site \(n+t-1\) for
\(0\le t\le n-1\). Thus the first \(s+1\) inputs must be zero. At
\(t=s+1\) the retained word is the ordinary \(1^{n-t}(01)^t\)
without its final one. Even allowing every subsequent input to be one
leaves the trimmed word \(1^{n-t-1}(10)^t\) at this time. That is
the second line of the wave for extension \(s+2\), giving the bound
by the common-prefix comparison.

## Which edges are added?

For \(n\le B\le 2n-1\), project every ordinary \(A_n\) edge onto
the first B bits at both ends. This identifies all completions of a
prefix. For **odd** B the resulting graph gives exactly the
mass-constrained paths. For **even** \(B=2d\) add the ordinary
\(A_d\) edges on balanced B-bit words. Then the graph is again
exact. Both sets of edges are projections of permutations, so each
weak component is strongly connected.

Indeed the vertices are exactly the prefixes with nonnegative height
throughout and at most n marks. Append the missing ones and then
zeros for a completion. From any vertex of positive height every
allowed input admits such a completion after the input, hence the
corresponding edge is present in the projection. At height zero the
input one still admits a completion. The last possibility is input
zero at height zero. This requires even B and gives exactly the
closed shorter sweep, since appending a zero to a complete Dyck word
leaves the ordinary Dyck action unchanged. This also proves closure
of the stated vertex set. The packed prefix has a unique completion.

## The penultimate cut is a choice between two widths

Take \(B=2n-2\), with \(n\ge2\). Every vertex now has a unique
completion, ending in 00 or 10. Identify it with its n-cell row.
The extra edges take
\((y,1)\) to \((A_{n-1}y,1)\). Equivalently, one can suppress the
last gate when it would change \((1,1)\) into \((2,0)\).

On the smaller rows define \(K(y)\) by the **first** positive
ordinary return from \((y,1)\) to a row \((K(y),1)\). Give this
edge its elapsed time as weight. Allow also unit-weight edges
\(y\to A_{n-1}y\). With \(U_0\) empty and
\(U_{j+1}=A_{j+1}^{-1}(U_j,1)\), the directed distance in this
two-choice graph gives

\[
 C_{2n-2}=2(n-1)+\operatorname{dist}(O_{n-1},U_{n-1}).
\]

Keeping only K gives the same formula for \(p_n\).
In fact the first visit to the section is \(O_n\) at time \(n-1\).
The last visit before the packed row must be \((U_{n-1},1)\)
exactly \(n-1\) steps earlier. To see this, the ordinary j-th
predecessor of \(R_n\) for \(0\le j\le n-1\) is the concatenation
\(U_j\Vert R_{n-j}\). For \(j>0\) the sweep inside \(U_j\) ends
with a singleton that pulls the entire packed head to its right.
The earlier predecessors with \(j<n-1\) all end with a zero, so
no added edge can enter them. Between the two forced segments,
successive visits to the section give precisely the two edge types.

These bounds do not control the cost of the last extension. At
\(n=15\) ordinary erasure takes 37 sweeps, the two-choice return
takes 99, and the period is 225. Computing K can still require
long excursions. [Tests](test_binary_clamp.py) check the common
prefix, return bounds and projected edge sets.
