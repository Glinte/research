# Rotation and arithmetic drift at two small code entries

Use the [triangular section code](frontier-rotation.md) w of an
ordinary head-one state. The first result extends the exact rotation
counter to **any number of separated zeros**. The second follows an
extra small entry past a fixed zero. The induced map on the m other
letters is

    u -> rot^s(u + delta),

with delta supported on at most two sites. A gcd decides between
a closed rotation and a drifting passage. One block of m/gcd(m,s)
events suffices to compute either a complete primitive lap or an
arbitrarily long first passage to a specified boundary. The algorithm
includes integer terminal-one counts and exact elapsed time.

A consequence is an explicit family at every odd width n>=7 with
no silent prefix, mass M, period exceeding a quadratic function of
M at fixed n, and a polynomial-binary-cost jump across that many
steps. These are large-mass states. The method below does not
continue general drifting states after their boundary exit, and gives
no subexponential canonical count.

## 1. Identities

Keep K,U,J,A and R from the [rotation proof](frontier-rotation.md).
Put G_h=U A^h K and R_h(a,b)=G_h R(a,b). In particular C there is
G_2 here. The section step and ordinary elapsed clock are

    V(a,c,b)=(c,R(a,b)),          time a+2.

The following rules follow from that proof, or by the same gates.

    R_h(a,(g,t))=(g-h,R(a+h,t))             if a>=1 and g>h.
    G_h(v)=v-h e_0+h e_last                 if v>0 and v_0>h.    (1)

For the first, the state before A^(h+1) is (g+1,J^(a-1)(0,K t)).
The leading cell sends h+1 units. Reading the result by U gives
the stated output. For the second, the positive first cell sends h
units into F(v[1:]) for F=I K. Use J F(y)=F(y+e_last) on positive
words. On one cell G_h is always the identity.

## 2. Arbitrarily many separated zeros

Suppose all zeros have index at least two, successive zeros are at
least three positions apart, and there is at least one zero. Delete
all zeros and add two to every letter that immediately followed a
zero. If every resulting label is at least three, the zero positions
stay fixed and the labels rotate left by one per V.

Indeed ordinary positive letters pass through the active first letter
unchanged. At an interior zero with following entries h,g, the
collision law for R and (1) give

    R(a,(0,h,g,t)) = (h+2,0,g-2,R(a,t)).

Here a>=3, h>=1 and g>=3 by the label assumption. The active letter
is restored, so all subsequent collisions use the same rule.
The final two cases are R(a,(0,h))=(h+2,0,a-2) and R(a,(0))=(a,0).
These formulas give the claimed rotation with the same shifts at
each step. The least rotation period k gives exactly k section steps.
Their ordinary duration is the sum of the first k labels plus 2k.

## 3. Two intervals for a moving small label

The next family has physical width n=m+3. Use a code of length m+2
with a zero at i, 2<=i<=m. Its compact list y has length m+1.
It deletes the zero and adds two to the following entry,

    w = y[:i] || 0 || (y_i-2) || y[i+1:].

Let u have m large entries in their order, and let l be 1 or 2.
Use the following two starting phases.

* Front means y=(l,u).
* Right means insert l in u at index i+1, requiring i<m.

An event ends at the next occurrence of that same phase. Write L
for its number of V returns, s for its left rotation of u, and
h=l+2. The endpoint and clock are

    u' = rot^s(u+delta),
    time = 2L + sum(u[:s]) + correction.                        (2)

| Phase | L | s | delta | correction |
|---|---|---|---|---|
| Front | i+l-1 | L-1 | h(e_(m-1)-e_s) if s<m, else zero | l |
| Right, i<m-1 | m-i+l-1 | L | h(e_(i+1)-e_(l-1)) | h [i+1<s] |
| Right, i=m-1, l=1 | 1 | 1 | zero | zero |
| Right, i=m-1, l=2 | 2 | 2 | 2(e_0-e_1) | zero |

For one event each u_j>=8 suffices. Between contacts, the ordinary
one-zero rotation continues to work for a small letter at any index
except 0 or i+1. At i a letter two means the following physical
letter in w is zero. This is allowed in the collision law. A one
never needs to occupy i. At all other traversed positions a small
positive letter simply passes. More explicitly the required guards
are that the active letter is at least three and, if i<m, the
letter at i+1 is at least three. In the traversed ordinary steps
these guards hold because each large letter changes by at most
four before the next event.

### Front contact

At l=1 the rule R(1,(0,b))=(1,0,G_3 b) and (1) put the one at
index i-1 of y. The large sublist is now u+delta, since the suffix
starting at u_(i-1) has transferred three from first to last.
At l=2 the rule R(2,(0,b_0,t))=(b_0+2,0,0,G_4 t) puts a two at
index i of y, transferring four along the suffix starting at u_i
if it exists. This uses R(0,t)=(0,G_2 t) and G_2(0,v)=(0,G_2 v).
In both cases s further rotations bring the small letter back to
the front. They read u[:s] without any correction. The first
contact read l, proving (2).

### Right contact

For a>=3 and a positive list t of large entries, the necessary
identities are

    R_2(a,(1))         = (a,1),
    R_2(a,(1,b,t))     = (b+1,t,a-1,1)      for large b,
    R_2(a,(2))         = (a+2,0),
    R_2(a,(2,b,t))     = (b+2,0,R_2(a,t)),
    R_2(a,(0))         = (a-2,2),
    R_2(a,(0,b,t))     = (b,t,a-2,2)        for b>=1.             (3)

For the first two, the three sweeps in R_2 start at
(2,J^(a-1)(0,K(b,t))). With a following b the third sweep
gives (b+1,A(1,K q)) for q=R(a-1,t)=(t,a-1). Applying U gives
the stated result, since U A²(1,K q)=(q,1) for positive q.
The latter equality follows by peeling q_0 and repeating on the
suffix, with the singleton base (1). For a leading two the three
sweeps start with head three. After two sends the third pulls
b+1, again exposing R_2(a,t) behind a zero. The no-b cases are
direct two-cell sweeps. For the last line use

    R(a,(0,b,t))=(b+2,0,G_2 R(a-2,t)),
    G_2(b+2,0,G_2 z)=(b,R(2,z)).

The second equality follows from
K(b+2,0,G_2 z)=(b+2,0,K z). The head sends twice, proving the
equality after U. Now R(a-2,t)=(t,a-2) is positive and passes
through R(2,...) unchanged before the appended two.

At the first zero the residual after emission is
R_2(u_0-2,(l,u[i+1:])). If l=1, (3) gives a one at the end of y.
The large letters have undergone one left rotation with three
transferred from u_0 to u_(i+1) if the latter exists.

If l=2, (3) first gives a second zero at compact index i+1.
For i<m-1 the large list at that time is rot(u) with four added
at index i and two subtracted at index i+1. For i=m-1 it is
rot(u) with two added at its last index. The last two rules in
(3) handle the new zero in the next step. The small letter is
again two and now at the end. The large list after those two steps
is rot²(u+delta) as in the table. These two steps read u_0,u_1.
In each case m-i-1 further ordinary rotations bring l back to i+1.
Only the increase at u_(i+1) can affect the additional clocks, as
recorded in the correction column.

## 4. Summing a drifting block

Set g=gcd(m,s), D=m/g and choose the block guard H=4n+16.
A block starts at a designated contact phase with all u_j>=H and
takes D events. Each large label receives each of the two indicated
corrections at most once in this block. In particular every event
satisfies its guard. After the block the large list is u+Delta with

    Delta = sum_(j=0..D-1) rot^(js)(delta).                      (4)

Thus Delta sums the two corrections by residue class modulo g.
For the table it vanishes exactly when g=1 or s=m. In the other
cases one residue class loses h units and another gains h units,
with two units instead in the final row.

The block clock is unchanged on repetition. In (2), when summing
the D events each original label contributes exactly s/g times,
because the reads are s consecutive entries and the starts
advance by s. The remaining terms depend only on the pattern.
Equation (4) has total sum zero.

The integer count of terminal-one visits is also unchanged.
At section code w=(a,v), the initial physical tail terminal is
the last entry of F(v). Thereafter the pre-step terminals are
those of J^j(0,K v), 0<=j<=a. Until j reaches the length of v
these are the last entries of K(v[j:]). At equality the value is
zero and thereafter it is j-|v|. Every large code entry within a
block remains at least H-10, accounting for its own label shift
and the intermediate collision shifts. In computing a triangle
or F, its original value can lose at most one per inverse sweep
and move only to the right. It therefore stays greater than one
through every such computation. All branch decisions and final
tests for equality to one are independent of its exact value. The
range of explicit j tests is also fixed, since a large a exceeds
|v|+1. This proves equality of the observable across blocks.

When Delta is zero, the code returns in at most DL section steps.
Testing each such step for the initial code gives its primitive
period and terminal-one count. When Delta is nonzero, the first
block boundary that fails the guard occurs after exactly

    q = min_(Delta_j<0) (1 + floor((u_j-H)/(-Delta_j)))

blocks. Multiply the first block's clock and observable by q, and
return u+q Delta. This is a first exit at **block boundaries**.
An ordinary return cannot occur during the passage. It would also
be a section return and would have to meet the same contact phase,
since the small entry only returns to its designated position
after L steps. The affine map (2) cannot have a periodic point
when its D-th power is a nonzero translation.

The [algorithm](frontier_contacts.py) executes at most DL=O(n²)
section returns for a passage, regardless of q. Each takes O(n²)
coordinate operations including the observation, plus integer
arithmetic on O(log(M+n+2)) bits.

## 5. A long passage with no independent silent prefix

For even m>=4 choose i=l=2, front phase, u=(a,...,a) and a>=H.
Here n=m+3, M=ma+2, s=2, L=3, D=m/2. With
q=1+floor((a-H)/4), the passage is

    initial w = (2,a,0,a-2,a,...,a),
    final large list = (a-4q,a+4q) repeated m/2 times,
    elapsed = q (ma+2m+8),     returns = 3mq/2,    visits = mq.

Indeed the shift in each event is 4(e_(m-1)-e_2) before rotation.
Every decrement contributes to a later head sum except on the last
event. An increment contributes to a later head sum only from the
first event. Thus the sum of head pairs in one block is
ma-4(D-1)+4, and adding the 8D constant terms gives the stated
clock. The last code entry stays large, so only the late injection
visits can occur, once per large head and twice per event.

The period is strictly larger than this elapsed time. At one of
the large-head sections the second physical coordinate exceeds n.
No prefix of length at least two can then be silent, by the
[terminal cap](terminal-cap-maximum.md). The first coordinate is
positive, excluding length one. Thus all these examples use
their full width.

Run `python -m unittest test_frontier_contacts`. Tests include
both event maps, primitive returns, drifting first passages checked
against direct ordinary sweeps, separated zeros, and masses with
more than 200 digits.
