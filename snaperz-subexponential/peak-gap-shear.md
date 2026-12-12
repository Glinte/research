# Alternating transfers and a skew form at odd residual width

Use the [shifted kernel coordinates](peak-gap-wide.md)
\(y=(A,B_1,\ldots,B_r,E)\) at odd width \(s\ge5\).
Write
\[
 r=s-2,\quad h=s-1,\quad
 T=(s-1)^2+d+q+\max(d+q-1,d+s-2)+s+5,\quad
 H=(2s^2+5)T.
\]
Use the [sections](peak-gap-three.md) \(C_2\) with at
least two entries below \(T\), and \(C_3\subset C_2\)
with at least three below \(H\). Study one first return
to \(C_2\) from \(C_2\setminus C_3\). A source has two
small entries below \(T\) and \(r\) large ones at least \(H\).

**Theorem.** Fix the two small positions and values. Fix
each large residue modulo the least common multiple of
\(d+1,2d+q+1\) and the nonzero \(|2t-d-1|\) for
\(2\le t\le d-1\). Whenever the result is still outside
\(C_3\), its large entries are an affine function of the
large inputs, with one additional choice of branch
specified below. All branches have integer linear part
\(B\) of determinant one preserving total and satisfying
\[
 B C B^\mathsf{T}=C,\qquad
 C_{ij}=\begin{cases}
 0&i=j,\\
 (-1)^{((i-j)\bmod r)+1}&i\ne j.
 \end{cases}
\]
The two small outputs are fixed on each branch. The
number of reduced updates and both terminal counts are
affine. The ordinary duration is affine at fixed mass,
or of degree at most two with varying mass.

Besides rotations of the large entries, the only linear
part, up to input and output rotations, is the following
operation on \(u=(u_0,\ldots,u_{r-1})\).

1. Append a zero.
2. Choose an even donor \(j<r\) by the guard below.
   Subtract \(u_j\) from every even index, adding it
   to every odd index.
3. Remove the resulting zero at \(j\).

These statements concern the linear part. The actual
updates include translations depending on the two small
entries, the residues and the donor. Several such
operations in succession can have infinite order.

On a branch admitting a result outside \(C_3\) the
affine formulas are valid up to and including outputs
that enter \(C_3\). Only the source and the selected
donor need to satisfy the stated guards.

## Exact guard and output

The extra branch is used precisely at
\[
 t=B_r,\quad z=B_{r-1},\qquad 2\le t<d,\quad
 z<T\le z+\delta,\qquad
 p=d+1-t,\quad\delta=t-p.
\]
All other positions must be large. Put
\[
 u=(E,A,B_1,\ldots,B_{r-2}),\qquad
 c_0=\delta,\qquad c_i=t+1\quad (i=2,4,\ldots,r-1).
\]
Choose the lexicographically least triple
\[
 (n,a,j)=\min_{0\le i<r,\ i\ \mathrm{even}}
 \left(1+\left\lfloor\frac{u_i-c_i-T}{\delta}\right\rfloor,
       ((i-2)\bmod h)+1,i\right).
\]
The first return takes exactly \(1+r(nh+a)\) updates.

For the output start with \(v=(u,z+t+1)\), subtract
\(p+1\) at index one, and subtract \(n\delta\) from all
even positions, adding it to all odd positions. Now take
\(a\) passes. In each pass add \(p+1\) to \(v_0\),
subtract \(t+1\) from \(v_2\), rotate the whole list left
one place and exchange \(p,t\). The output is
\((v_0,p,v_1,\ldots,v_r)\), with the entries at positions
one and two below \(T\).

## Proof of the guard

The [one-small-coordinate table](peak-gap-modes.md)
and [single-pair argument](peak-gap-three.md) already
give the theorem for direct core steps, single-donor
transfers and zero drift. The only other route starts
with one small symbol \(B_j=b\), \(2\le b\le d-1\), in
the first exterior row. Every other entry is at least \(T\).

The inverse update on these other entries uses a fixed
permutation and shifts. Indeed \(F^{-1}=SL\) uses the same
two involutions as \(F=LS\) in the opposite order, so the
large-label displacement bound applies unchanged. For
arbitrarily large entries the previous one-small symbol
is prescribed by the table. The inverse affine rule read
off in that case works all the way down to the guard \(T\).
If \(j>1\) its previous update was rotation and therefore
could not have come from \(C_2\). For \(j=1\) the only
possibility is \(b=p=d+1-t\), previous final middle
entry \(B_r=t\), and first exterior row
\[
 (E,p,A-p-1,B_1,\ldots,B_{r-2},z+t+1).
\]
Thus the other previous small entry is \(z=B_{r-1}\).
The inverse rule increases \(A\) relative to its new
position, so that slot cannot have been small.

Delete the one small symbol from the exterior row.
The table gives exactly the passing rule above every
\(r\) updates. Each pass has \(r-1\) plain rotations and
one special step. In \(h\) passes every large slot
returns to its label and position. The displacement is
\(-\delta\) on the even labels and \(\delta\) on the odd
ones. Only the old label \(z\) can leave the exterior
during this first lap, by the choice of \(H\). If it
does, the duration and label motions are fixed by the
small inputs, as in the direct case. If \(\delta\le0\),
the old \(z\) would decrease or stay fixed. Its first
crossing below \(T\) is then already in this first lap.
More explicitly, its initial index \(h-1\) experiences
a subtraction of \(p+1\) before the addition of \(t+1\),
so its minimum is \(z+t-p=z+\delta\). This proves the
guard distinguishing a long simultaneous passage.

With \(\delta>0\) the even labels are all the donors.
An even index \(i\ge2\) first loses \(t+1\) on pass
\(i-1\), numbering passes from one, and later gains
\(p+1\). Index zero gains first, losing \(t+1\) on
pass \(h-1\). The respective minima are \(u_i-c_i\).
These decrease by \(\delta\) per full lap and are attained
in the pass order used in the triple. All the receiving
labels have already survived the first lap. This gives
the stated first crossing and the output construction.

On fixed residues, \(n\delta=u_j+\mathrm{constant}\).
Removing the failed donor entry gives exactly the linear
part in the theorem. All counts on a full exterior lap
are fixed by the small symbol except the duration. Each
pass reads \(r\) consecutive large labels as heads, omitting
one of the \(h\). The large list rotates one place per
pass, so every label is omitted once during a lap. Hence
that duration is \(r\sum v_i\) plus a constant. It is
fixed at fixed total. The initial step and remaining
partial lap have affine duration. This proves the weight
claim by the [terminal tests](peak-gap-observe.md).

## Proof of the matrix identity

Rotations preserve the cyclic matrix \(C\) and have
determinant one since \(r\) is odd. For the other operation
give its rows the old indices \(0,\ldots,r\) except \(j\).
Before the last row they are
\(e_i^\mathsf{T}-(-1)^i e_j^\mathsf{T}\).
The last row is \(e_j^\mathsf{T}\). Expanding along it gives
determinant \((-1)^{r-1+j}=1\). The column sums are one
since the alternating vector on \(r+1\) slots has sum zero.

For two old indices \(i<k<r\) one has \(C_{ik}=(-1)^{i+k}\).
The pairing of the corresponding rows stays the same when
both are on one side of \(j\), and changes sign when
\(i<j<k\). This is exactly the parity change after deleting
\(j\). Pairing an earlier row with the last gives \(C_{ij}\),
again the required parity since \(r\) is odd and \(j\)
even. This proves \(B C B^\mathsf{T}=C\) throughout.
The kernel of \(C\) consists of constant vectors, since
adding adjacent rows leaves just the difference of the
two adjacent entries.

Run `python -m unittest peak_gap_shear_test`. The
[code](peak_gap_shear.py) evaluates the simultaneous
passage and checks the matrix identity independently
of the general first-return program.
