# The even wall recursion needs no register

On the diagonal at even mass, the [wall port](wall-ports.md)
algorithm always has register zero. This holds **inside every
recursive request**, including the ones needed for births, mates
and durations. One can halve all address digits, use just even
masses, and express the two costs as a single sum along a path.
The [algorithm](wall_even.py) does this on demand. The size of the
path and of the lower requests remains open.

## Half units

At mass 2m take the [stack](wall-stacks.md) addresses with even
digits, written in half units as x. Throughout this note x stands
for the full address 2x. Its label consists of its positive mate
Qx, a cost c and a span l. The original first mass and initial
duration are
```
    B = 2c - [l>0],           g = 2l - [l>0].
```
The address is present for c<=m, and its positive duration excluding
departure is twice
```
    L_m(x) = m-c+l.
```
Thus old addresses at this mass are exactly those with positive L.
Write W_m for the outside matching, with the original duration D
divided by two. Let J_m be this matching induced on the old
addresses, i.e. skip new addresses by alternating W and Q. Start
and end with W. Its duration is again in half units.

The empty address has c=1 and l=0. All three mates are identity
where defined, with both outside costs one. The complete extension
rules are as follows.

* Extend x by v with 0<=v<L_m(x). If v<l, the label of (x,v)
  is ( (Qx,l-1-v), c, 0 ).
* Otherwise put r=c+v-l and let W_r(Qx) have endpoint z and
  duration d. The label is ( (Qz,L_r(z)), r+1, d ).
* At v>0 both W_m and, where defined, J_m have endpoint
  (Qx,L_m(x)-v) with duration one.
* At v=0, W_m uses J_m(x), appends zero to the output, and adds
  one to the duration.
* To take J_m on (x,0) one has c(x)<m. Alternate J_m and Q on
  the shorter names from x, beginning with J_m, stopping on first
  reaching a name y with c(y)<m after J_m. Return (y,0).
  The charge is **one plus the J_m durations and all the spans
  crossed by Q**.

Here is the induction proving the formulas and closure. Low stack
indices are exactly the v<l case, so their reflection in original
units is even. At higher indices the mass requested is B+2v-g=2r.
The lower reflection has even digits and even duration by induction.
The resulting new span is its half duration d. This proves the
label rule. At a positive digit the W edge is short and preserves
evenness. When its starting address is old, c(x)<m. A low output
digit then has cost c(x)<m and a high one has positive span.
Either way the other address is old. At zero, the W rule is the
stack's induced edge on the shorter names. A skipped new name has
B=2m and g=0, so that Q itself charges zero in this induction.

For J_m at zero, expand the W rule once. At the arrival name y,
L_m(y)>0. If c(y)<m then (y,0) is old. Otherwise c(y)=m and
l=L_m(y)>0. This entire stack is new. Starting at zero, a low Q
reflects the digit in [0,l-1] and a short W reflects in [1,l-1].
Their composition increases the digit by one until the last Q
reaches zero in the stack of Qy. These l-1 short W edges charge
l-1 and all the Q edges in the new stack are free. Each lower J
edge was charged with an extra one. Combining the extra ones with
the short edges gives the stated rule, including the final one.
This is also exactly register zero throughout the contracted port
rule since g=2l-1 at the skipped stack. The computation can stop
at any fixed edge by retracing, charging it once and the path to
it twice. All calls to matching operations decrease the address
length, including the calls for the label.

## Diagonal path

For n=2m>=4 use length n-3 and start with all digits zero.
Alternate Q and J_m, beginning with Q. Stop at the next fixed
edge. At every distinct name visited, including the endpoints,
add
```
    l + duration of J_m        to half the packed period,
    l                          to the terminal visits.
```
The number of positive runs equals the terminal visits. Indeed
old names here all have B=n-1 by the minimum cost of n-2 ones,
so c=m and l>0. The arc from one zero port to the other through
the top stack uses l positive edges of zero duration and l-1
short outside edges. The exterior duration is one plus the J
duration, giving the sums by [port counting](wall-ports.md).
Equivalently, on this last path every name is (x,0) with x at
mass n-2 and length n-4. At that length B is necessarily n-2,
so the label uses W at this smaller mass with L=0. For n=2
the direct period is two with one terminal visit.

Run `python3 -m unittest test_wall_even test_wall_ports test_wall_stacks`.
The checks cover the full even address sets and all their mates
through mass twelve, packed widths through 36, and width 42 with
period 185444 and 524 visits.
