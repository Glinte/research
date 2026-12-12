# Even and odd residual widths give different transfers

Use the [one-small-coordinate theorem](peak-gap-wide.md)
for \(F=LS\). Let \(s\ge4,\ d\ge1,\ q\ge0\), set \(N=d+q\)
and \(r=s-2\). Write the shifted coordinates as
\[
 (A,B_1,\ldots,B_r,E)=(a+N-1,b_1,\ldots,b_r,e+d+r).
\]
Fix a single small coordinate below the threshold \(T\),
with all the others at least \(T\). The evolution as long
as this remains true has a finite list of possible routes.

**Theorem.** Within \(2s^2\) steps the symbolic route restores
the small symbol and the labels of all large coordinates.
At even \(s\), the net change is zero or a transfer of
\(d+1\) or \(N+d+1\) from one label to another. At odd
\(s\), another possibility is a simultaneous translation
by \(2t-d-1\) on half the large labels and its negative
on the other half, for \(2\le t\le d-1\).

The two single-pair transfers have lap duration determined
by mass and starting symbol alone. These conclusions concern
the affine rules on the large coordinates. They describe the
actual trajectory until another coordinate becomes small.
The bounds on entering this region in the previous theorem
are unchanged.

## Complete table

The following rules use one-based middle indices. Unlisted
entries in a displayed list stay in their indicated order.
All cases outside this table rotate the tuple one step right.
For \(q<s\), some of the zero rules below affect symbols
of value at least \(N\) as well.

1. For \(B_j=0\), delete it from the list \(B\) and add
   one to its successor there, if present, giving \(V\).
   Put \(\epsilon=[j=r]\). The output is
   \[
   \begin{cases}
    (E+\epsilon,N-j,A-N+j-1,V)&j<q,\\
    (E+\epsilon,0,A-1,V)&j=q,\\
    (d+j-1,A,V,E-d-j+\epsilon)&j>q.
   \end{cases}
   \]
2. For \(B_1=1\) the output is
   \[
    (E,d,A-d-1,B_2+2,B_3,\ldots,B_r).
   \]
   For \(B_j=1,\ j\ge2\), exchange this one with its
   predecessor in \(B\). If \(j<r\), transfer two from
   that predecessor to the successor of the one in the
   original list. With \(V\) the result, output \((E,A,V)\).
3. For \(B_r=t,\ 2\le t\le d\), output
   \[
    (E,d+1-t,A+t-d-2,B_1,\ldots,B_{r-2},B_{r-1}+t+1).
   \]
   For \(d<t<d+r\), put \(j=t-d+1\). On the list
   \(B_1,\ldots,B_{r-1}\), subtract one at index \(j-1\)
   and add \(t+1\) at the final index. Insert zero
   immediately before the adjusted entry at index \(j-1\).
   With \(V\) this new list, output \((E,A,V)\).
4. For \(E=t,\ d+r\le t\le N-2\), output
   \[
    (B_r+t+1,N+d-1-t,A+t-N-d,B_1,\ldots,B_{r-1}).
   \]
   At \(E=N-1\) output
   \((B_r+N,0,A-1,B_1,\ldots,B_{r-1})\).
5. If \(q=0,\ A=d\), output
   \((E,0,B_1+d,B_2,\ldots,B_r)\).

## Verification by creation

The earlier displacement bound makes the entire rule
independent of how large the other coordinates are.
We may therefore take every unspecified large input
arbitrarily large in this verification. Use \(P\) for the
ordinary sweep, \(I=P^{-1}\), \(J\) for injection and \(D\)
for reflection. Subscripts specify widths when needed.

### The reflection of one exceptional middle entry

For large ends and all middle entries positive write
\[
 D_s(a,B,e)=(e+s-1,\Theta(B),a-s+1).
\]
When all middle entries are at least two, with at most
one bounded, \(\Theta\) is reversal. If \(B_j=1\), remove
the one, add two to the following entry if present,
reverse the shortened list, undo the addition on that
same slot and put the one back at \(j\). This gives
\(\Theta(B)\). For \(B_j=0\), take \(V\) from rule 1.
Then
\[
 D_s(a,B,e)=(j,e+r-j+[j=r],\operatorname{rev}V,a-s+1).
\]

Here are details of the induction. With
\(D_{s-1}(B,e)=(u,Y)\), [saturated creation](binary-mass-retiming.md)
gives
\[
 D_s(a,B,e)=(u+1,T_*(Y),a-s+1),
\]
where \(T_*(Y)\) repeatedly sweeps the remaining list once,
records its new head plus one and drops that head.
The first injection pulls \(u\) and runs the sweep on \(Y\).
Each further injection performs the corresponding operation
on what remains.

For a positive list \(Y\) of length \(l\) with nonfinal
entries at least two, \(T_*(Y)\) simply adds \(l\) at
the last position. Each removed head loses one in the
sweep, and each earlier sweep adds one to the last entry.
This proves reversal by induction when the exceptional
entry has index at least two. At index one for a bounded
entry at least two, apply involutivity to the reversed
case. The three-cell base is
\(D_3(a,b,e)=(e+2,b,a-2)\) for \(b\ge1\).

For a single one at position \(h<l\) of \(Y\), first add
\(l\) at the end. Then when \(h<l-1\), replace
\((1,u,v)\) at \(h\) by \((u+2,1,v-2)\). When \(h=l-1\)
just exchange the final two entries. Indeed in the first
case the pull of \(u\) and the next step from zero sweep
the still-positive tail twice before the next head removal.
In the second case these tail sweeps are empty. This rule
advances the position of the one from \(j-1\) to \(j\)
in the induction and gives exactly the stated shifted
reversal. At \(j=1\), the inner reflection is
\(D_{s-1}(1,B_2,\ldots,e)=J(0,D_r(B_2,\ldots,e))\).
The list \(Y\) then starts with zero. Its first head
removal gives one and the suffix from the inner reflection
has had two sweeps, subtracting two at its start and
adding two at its end. On a one-cell suffix the effects
cancel. This gives the same rule.

For a zero at \(j\ge2\), the smaller zero formula supplies
\(u=j-1\) and \(Y\) has all large entries. For \(j=1\)
use \(D_{s-1}(0,B_2,\ldots,e)=(0,D_r(B_2,\ldots,e))\)
and again the ordinary positive-list calculation. The
base \(D_3(a,0,e)=(1,e+1,a-2)\) gives the zero formula
at \(r=1\). This finishes the induction.

### Composing with the powers and the tail reflection

If the first entry \(v\) of a word is large and its
middle entries are positive, ordinary sweeps transport
one unit per step from first to last until the head is one.
When \(v\le b\), and the rest of the input is large,
the \(b\)-step rule after the first pull is
\[
 P^b(v,w_1,\ldots,w_\ell)=
 (w_1+1-h,J^h(0,P V)),\qquad h=b-v,
 \quad V=(w_2,\ldots,w_{\ell-1},w_\ell+v-1).
\]
Indeed the \(v\)-th sweep performs the pull, then there
are \(h\) injections from the enlarged head. The
[creation exchange](family-reversal.md) gives
\[
 D J^h(0,P V)=(h,I D V).
\]
Thus after this first pull in the \(q\) power, applying
\(L\) to the tail gives \(I^d(h,I D V)\). With \(h>0\)
these inverse sweeps move \(d\) from last to first. With
\(h=0\) they do the same on the suffix after the zero.
This proves rules 1 and 4 when the first pull occurs.
In rule 1 the first two entries before the power are
\(j,e+r-j+[j=r]\). For \(j>q\) no pull is needed and the
positive-transport computation on both powers gives the
last row of rule 1. In rule 4 the first entry is
\(e+s-1=t-d+1\), so \(h=N-1-t\).

If the first pull instead occurs in the \(d\) power on
the tail, the entire tail operation is
\[
 D P^d(v,w_1,\ldots,w_r)=
 (h+1,D_r(w_1-h,V)),\qquad h=d-v.
\]
To see this apply creation to the preceding \(P^d\)
formula. One injection into \((0,h,I D V)\) gives
\((h+1,0,D V)\). There remain \(w_1-h\) injections on
its tail. This covers the first case in rule 3 and the
\(B_1=1\) case in rule 2.

When \(B_r=t\) with \(d<t<d+r\), the \(d\) sweeps leave
a positive tail head \(h=t-d<r\). The reflection of
\((h,w_1,\ldots,w_r)\) now uses only \(h\) injections.
The result starts with \(w_r+r\), followed by
\(w_{r-1},\ldots,w_{r-h+1}\) and a zero.
The rest is a single sweep of
\((w_{r-h},\ldots,w_2,w_1-r+h)\), interpreted as the
singleton \((w_1-1)\) when \(h=r-1\).
This follows by propagating the fresh zero in the
creation identity and proves the insertion in rule 3.

For the remaining case \(B_j=1,\ j\ge2\), both ordinary
powers act by positive transport. The two middle-list
operations are the shifted reversal at \(j\), then,
after removing its first entry, the shifted reversal
at \(j-1\). The second addition cancels the first
subtraction, leaving the exchange and the two changes
in rule 2. At \(j=r\) neither shift is present.
If \(A\) is small, write \(S=D P^{-q}\) and put
\(h=a+q-1\). The inverse power raises \(a\) to \(h+1\)
and removes \(q\) from \(e\). After one injection in the
reflection, the remaining tail is \(J^h(0,P V)\) with
\(V=(B_r,\ldots,B_2,B_1-r)\). As above its transform under
\(L\) is \(I^d(h,I D V)\). This yields rotation if \(h>0\)
and rule 5 if \(h=0\). All other cases use positive
transport and ordinary reversal.

## Summing the symbol cycles

Use \(W=A+\sum B_i+E\). Whenever only symbols of value
at least \(N\) occur, ordinary rotation suffices. Here are
all the lower symbols, organized by routes in the table.

* Start at \(B_1=0\) with \(q\ge2\). The next small value
  \(N-1\) advances from \(B_1\) through \(B_r\), then
  through \(E=N-1\) or an inserted zero at \(j=q\)
  before returning to \(B_1=0\). The large vector
  \((A,B_2,\ldots,B_r,E)\) becomes
  \((E+N,A-N-1,B_2+1,B_3,\ldots,B_r)\).
  This shifted rotation closes after \(s-1\) such passes.
  For \(q=1\), rule 1 alone gives a shifted rotation
  on the same labels with zero net displacement. For
  \(q=0\) use rules 1 and 5, which give
  \((E-d-1,A+d,B_2+1,B_3,\ldots,B_r)\).
  A remaining symbol \(A=t,\ N\le t<d+r,\ t\ge d+1\)
  rotates until reaching \(B_r\). Inserting the zero at
  \(j=t-d+1>q\) and applying rule 1 restore the initial
  row exactly, in \(s\) total steps.
  For \(B_j=1\) with \(j\ge2\), delete the one. The
  remaining labels rotate with fixed shifts of zero sum,
  so \(s-1\) steps also suffice there.
* From \(B_1=1\), if \(d=1\) rule 2 is another
  shifted rotation with zero net displacement on the
  remaining labels. For \(d\ge2\) the value \(d\) traverses the middle
  coordinates, giving a return in \(s-1\) steps. It
  transfers \(d+1\) from \(A\) to \(E\). Summing the
  first entries plus one gives duration \(W+s\).
* From \(B_1=t,\ 2\le t\le d-1\), the next \(r\) steps
  give \(B_1=t'=d+1-t\). On the \(s-1\) large entries
  in their old order, add \(t+1\) at zero-based index
  zero, subtract \(t'+1\) at index two, then rotate left
  once. With even \(s\), over \(2(s-1)\) such passes every
  label experiences both signs at both parities, so the
  net change vanishes. With odd \(s\) take just \(s-1\)
  passes. The net change at even label indices is
  \(t-t'=2t-d-1\) and at odd indices its negative.
* From \(B_1=t,\ d+1\le t\le N-2\), take \(s-1\) steps.
  After \(B_r=t\), the next small coordinate is either
  an inserted zero or \(E=t\). Both alternatives give
  \[
   (A+t+1,\ t',\ B_2-t'-1,\ B_3,\ldots,B_r,E),
   \qquad t'=N+d-1-t .
  \]
  Another \(s-1\) steps restore the symbol, transferring
  \(N+d+1\) from \(B_2\) to \(A\). The two passes last
  \(2W+2s-1-N-d\) sweeps, since each pass reads all
  coordinates except the small one once.

These routes include every inserted zero and every admissible
small value of \(E\). Starting at an intermediate symbol
just permutes the large labels and alters their offsets.
It preserves the displacement multiset. The durations of
the two single-pair transfers change by constants since
changing the starting phase replaces each omitted clock
by its translate.

Run `python -m unittest peak_gap_modes_test`. The
[rule checker](peak_gap_modes.py) tests all small symbols
for the selected parameter triples against the defining
reflections, then checks the transfer formulas through
residual width 19.
