# A reflected boundary return that closes recursively

Let \(t=s+1\). The long part of a [threshold-two
return](peak-gap-terminal.md) is a positive first return from
\(V_{j,s}\) through \(V_{j,t}\). Reflect its input and put
\[
   B_{j,s}=\operatorname{Ret}_{V_{j,s}}
              (R_{j,t,1}R_{j,t,2}) E_{j,s}.
\]
This is a weighted involution. Its computation below needs only
short coordinate operations and \(B\) and \(R_2\) queries of
strictly smaller width. Returning to a fixed edge lets us stop the
computation in the middle of any symmetric subpath. The lengths
of the other subpaths remain to be bounded.

As usual \(H\) denotes one [marker step](peak-gap-code.md). Use
\(N,D\) for its zero and one predecessors, with
\(N(\varnothing)=\varnothing\). Write \(L_s\) for a positive
append giving total excess \(s\), and say a word is an
\(s\)-lift if it has this form. In particular it ends in a
positive pile and has exact excess \(s\). The subscripts on
\(E\) below omit width when clear from its argument.

## Cutting the low edges

Use the [two copies](terminal-recursion-path.md) at width \(j\),
excess bound \(t\). Internal edges are \(F_c=R_{j,t,c}E_t\) in
copy \(c\), with zero-cost crossings by \(E_t\). Starting in copy
one at \(E_s x\), cross, take the internal edge, cross back, and
take the internal edge again. This applies \(Q_{j,t}=R_{j,t,1}
R_{j,t,2}\) once. A return to low excess \(\delta\le s\) thus
occurs precisely at the first **low internal edge in copy one**.
Indeed \(F_1\) acts on the low set as \(E_s\) at cost one by
the [marker theorem](terminal-recursion.md).

Designate these edges as cuts. If a route reaches the cut at
\(E_s y\), the final unit step gives the answer \(y\). Starting
at \(E_s y\) retraces the route and takes the corresponding final
step at \(E_s x\). This proves weighted involutivity of \(B\),
including fixed points. A fixed edge on the uncut portion makes
the route retrace itself. At elapsed time \(a\) before such an
edge of weight \(b\), return \(x\) at cost \(2a+b+1\).

## Entrance

Check \(x,Nx\) in that order. If neither is an \(s\)-lift,
\[
                    B_{j,s}(x)=E_s N^2 x
\]
with cost two. Otherwise write the first such lift as
\(N^e x=L_s(v)\), \(e=0\) or \(1\). With elapsed time \(e\),
begin the internal rule below at node \(w=Nv\), copy \(2-e\).
A node \(w\) denotes the \(t\)-lift \(L_t(w)\) of width \(j\).

In fact \(E_t E_s x=Nx\) on low arguments. This follows by
inverting \(R_{j,t,1}E_t=E_s\) there, since \(Nx\) has excess at
most \(t\) and returns to \(x\) immediately. The first crossing
therefore gives \(Nx\). It is low unless \(x\) is an \(s\)-lift.
If low, the copy-two edge also gives \(E_s\) at cost one, because
the internal edges agree off the \(t\)-lifts. Thus the next
crossing gives \(N^2x\). Finally
\[
                  N L_s(v)=L_t(Nv)
\]
by applying the inverse gate to the terminal pile of \(L_t(v)\),
which is at least two. This proves the entrance rule, also for
empty input.

## Internal step and next crossing

At node \(w\), copy \(c\), put \(k=j-1\). The internal step
from the [contracted path](terminal-recursion-path.md) sends
\(w\) to
\[
   R_{k,t,2} E_t w \quad(c=1),\qquad
   B_{k,t} w      \quad(c=2)
\]
at cost one plus the indicated cost. Apply the fixed-edge rule if
possible. Otherwise rename the result \(w\) and follow its crossing
route up to the next node or cut as follows.

1. If \(H(w)\) drops to \(v\), evaluate
   \((y,d)=R_{k-1,t,2}v\) with its weight. Continue at node
   \(D(E_t y)\) with added time \(d\). Indeed the first marker
   move from \(L_t(w)\) empties its terminal. Until the first
   subsequent positive value all crossed internal edges have
   excess \(t\). To see this, a crossing from a marker word
   \(z\) takes the internal edge from \(E_t z\) to \(H z\).
   Both internal maps preserve the low set and hence also the
   high set. The marker keeps excess \(t\) throughout by its
   empty terminal outputs. The next positive value is one, so
   the chain length is \(1+d\) and endpoint before reflection
   is \(L_t(y)\) by the threshold-one rule.
2. If \(H(w)=v\) takes no drop and \(\delta(v)=t\), the marker
   at \(L_t(w)\) drops immediately. Continue at node \(E_t v\)
   with zero added time.
3. Otherwise \(H(w)=v\) takes no drop and \(\delta(v)\le s\).
   The marker at \(L_t(w)\) reaches \(y=L_s(v)\) in one tick
   with low excess. If \(c=2\) this tick uses the cut, so return
   \(y\) with one added tick. If \(c=1\), take that tick and
   check \(H(y)\). A non-drop stays low and uses the cut, so
   return \(H(y)\) with two added ticks in all. A drop lands at
   node \(E_t H(y)\) with just one added tick in all.

For each continuing route of weight \(b\), flip the copy exactly
if \(b\) is even. There are \(b+1\) crossings. If both copy and
node stay the same, use the fixed-edge rule with this whole
route as the edge. This accounts for a folded central unit run
as in the [path count](terminal-recursion-path.md).

Together with the rule that \(R_{j,s,2}\) on a drop to \(v\)
calls \(B_{j-1,s} E_s v\) and lifts its output, this is closed.
Every nontrivial recursive query loses at least one site and
never increases the sum of prefix width and excess bound. At each
\((j,s)\), all routes in the cut graph have disjoint interiors
up to reversal. With a full cache the number of internal steps
there is therefore \(O(|V_{j,s+1}|)\) across all queries. This
still allows exponential work. Without caching every internal
iteration charges at least one tick in addition to the child
costs, giving work at most polynomial in width and mass times
the returned duration.

Run `python3 -m unittest test_terminal_recursion_boundary` to check
the [recursion](terminal_recursion_boundary.py) against both
thresholds and the full first return through \(j+s=7\), plus the
packed statistics through \(n=30\).
