# Close a projected component by intervals in the last digit

At width \(N=m+d\), with \(m\ge3\) visible cells and \(d\ge2\)
hidden cells, consider all labels reached by the
[projected component](prefix-thresholds.md). Write each label in
[binary marker code](peak-gap-code.md). Keep the counts of zeros
following its successive ones, including zeros after the last one.
This is the [wall address](wall-stacks.md) of length \(m-2\).

**Theorem.** For any fixed first \(m-3\) digits i, let the last
digit u range over the reachable labels. It suffices to store
at most two arithmetic progressions with step one or two.
The [algorithm](prefix_stacks.py) closes the component and counts
all its visible rows at all surpluses without expanding those
progressions. A single progression can already contain 436 labels
of surplus zero at \(m=18\).

## The matching graph

Write \(B_i,g_i\) for the first mass and initial number of extra
ticks in the positive run of address i at the **narrower** wall.
These and its positive mate \(Qi\) are independent of mass. Put
\(T_r(i)=r-B_i+g_i\). At the wider wall of m visible cells,
the available vertices at mass r are
\[
           (i,u),\qquad B_i<r,\quad 0\le u<T_r(i).
\]
Use the two [wall matchings](wall-stacks.md#the-recursion)
Q and \(W_r\) on this set. They represent exactly the
same dynamics as the threshold rule. Indeed just before a
positive last cell is pulled, the earlier prefix has code
\(C_i0^u1\). After that pull the earlier \(m-2\) cells
have code \(C_i0^u\) by the marker drop. This gives
\(X(v,r-m)\) with v the decoding of those bits. The next
such pull therefore gives
\[
                   \pi_{r-m}= QW_r.
\]
At a given vertex the positive duration is \(T_r(i,u)+1\),
and the following zero duration is \(D_r(i,u)-1\), where D
is the outside matching weight.

Close under Q and every \(W_r\) separately, for \(m\le r\le N\)
where available. This gives exactly the desired set. Extend
each \(W_r\) by Q on unavailable vertices, possible since Q
preserves the first mass. Then Q conjugates each \(\pi\)
to its inverse. Any product of matchings can be written as a
product of the \(\pi\)'s and their inverses followed on the
right by at most one Q. On the all-zero start even that Q
can be replaced by \(\pi_0\) since \(W_m\) fixes it. Inverses
cost no new reachability because all the permutations are finite.

## Which digits are interchangeable?

Fix \(i\), let \(g=g_i\) and \(L=N-B_i\ge1\). The stack has
digits 0 through \(g+L-1\). Keep for now only the internal edges
\[
\begin{array}{ll}
 (i,u)\sim(Qi,g-1-u)     & 0\le u<g,\\
 (i,u)\sim(Qi,g+l-u)     & 1\le l\le L,\quad 1\le u<g+l.
\end{array}
\]
They are the low Q edges and the positive-digit \(W_{B_i+l}\)
edges. The stack at \(Qi\) has the same g and L.

* For \(L\ge2\) all positive digits in the two stacks are
  connected. Indeed the reflections at \(l=L-1,L\) in order
  increase each digit from 1 through \(g+L-2\) by one. The
  last reflection also connects the stacks. At \(g\ge2\) both
  base digits join them. At \(g=1\) the two bases join each
  other separately. At \(g=0\) each base stays separate.
* For \(L=1,g>0\), applying the low Q and then the available W
  increases every digit up through \(g-2\) by two. All internal
  edges change the stack and send parity p to \(g-1-p\bmod 2\).
  This gives one parity interval per stack in a connected piece,
  unless \(Qi=i\) and g is even, when both parities join. For
  \(L=1,g=0\) there is just a base digit with no internal edge.

This proves the claim on the possible digit sets. The unused
edges can join these pieces but never split one.

## Closing the pieces and computing the weights

Visit one attained progression at a time, keeping both stacks
when a piece involves two. At mass r from \(B_i+1\) through N,
there are only two kinds of unprocessed edges.

1. If zero is present, follow \(W_r(i,0)\) by the
   [preceding wall's first return](wall-ports.md#recursion-with-only-two-register-values).
2. The only possible **new** high digit is \(u=T_r(i)-1\).
   If it belongs to the progression, put
   \(k=Q W_{r-1}Q i\) and add
   \((k,T_{r-1}(k))\). This is its Q mate at every mass from
   r onward.

For counting at each r, add one zero tick per available digit
and \(D_r(i,0)-2\) extra if zero is present. Every low digit
contributes \(r-B_i\) positive ticks. Every previously seen high
digit contributes one more positive tick than at the preceding
mass. The new high digit contributes \(D_{r-1}(Qi)\) at birth.
These are the two birth rules of the wall recursion. All sums use
one pass through the masses per reached progression.

With the narrower tables supplied this uses polynomial work in
N per reached progression, even for exponential endpoints. From
N and m alone the program uses [memoized ports](wall_ports.py).
It must pay for those recursive requests as well. The port
first returns have disjoint interiors up to reversal at each
wall and mass. Thus the bit cost is polynomial in N times the
number of distinct table requests and reached progressions,
with dictionary lookup overhead. A small number of final
progressions alone does not ensure a fast constructor.

## Checks

The [tests](test_prefix_stacks.py) include a direct search of
the internal reflections, both with and without a fixed Q mate,
and comparison of every reached label with the independent
threshold program through total width 14. They also check
separate surplus counts and the completion bound.

| Visible m | Hidden d | Progressions reached | Labels at maximum mass | Visible rows at all masses |
|---:|---:|---:|---:|---:|
| 16 | 2 | 15025 | 29990 | 345364 |
| 17 | 2 | 1 | 1 | 1404 |
| 18 | 2 | 1 | 438 | 4213 |
| 22 | 2 | 21684 | 40242 | 441705 |
| 23 | 2 | 69571 | 134968 | 1507505 |

    from prefix_stacks import projected
    for m in (16, 17, 18, 22, 23):
        x = projected(m, 2)
        print(m, len(x.bands), x.runs[-1], sum(x.rows))

At \(m=18\) the single progression for **every** \(d\ge2\)
has first fifteen digits zero and final digit \(0,\ldots,435+d\).
Indeed the [sixteen-cell kernel](wall-kernels.md) has \(B=17\)
and \(g=435\) at the preceding wall. Its zero address is fixed by
both matchings. The internal rules give the complete stack and
neither kind of unused edge leaves it.
