# Exponential rank for a scalar waiting time at one cell

Fix a physical site i. Look at that one cell after each application
of the squared inverse sweep. Ask for the first positive sample at
which the occupancy equals one. At width n>=14r+40 there is a site
i for which the **number itself** has separated rank at least 2^r
over every field, on Catalan inputs with both root colors zero.
The same is true if only its parity is returned. The clock is at
most 2r+3 samples on every input used in the proof.

For even n>=46r+92 the same assertions hold **inside the two even
sectors** with a modified query. Sample every fourth inverse sweep
and test for occupancy two. In both results the cut is immediately
after the observed site, in whole cells or in binary Dyck order.
Inputs start with a head at least 17 and sixteen zeros.

Here a separated representation of width d is a sum of d products,
each product using a function of the left substring and a function
of the right substring. Both functions can be arbitrary. The table
may have arbitrary entries off the promise. As usual the rank bound
also applies to a matrix product with d as the bond dimension there.

These clocks use **no endpoint data**. This changes an important
hypothesis of the [whole-cell power result](physical-power-rank.md).
The cell is interior, the sampling stride matters, and these inputs
have no erodibility or canonical-cycle guarantee. An efficient
algorithm for the terminal return time could therefore still exist.
All witnesses here can themselves be evaluated in polynomial time.

## Two inputs and a final marker

Take a,b in {0,1}^r with r>=1, and independently choose d=2 or 3.
We realize precisely the following list of hits in the first 2r+d
samples, in order.

    2j for 1<=j<=r with a_j b_j = 1,   followed by 2r+d.      (1)

The left substring depends only on a, the right only on (b,d).
Thus the indicator of a first hit at 2r+d for fixed d is the
disjointness matrix

    D(a,b) = product_j (1-a_j b_j).

This is the r-fold tensor power of the two by two matrix with
rows (1,1) and (1,0). Its determinant is a unit over every field.
For the numeric clock take the column for (b,3) minus the column
for (b,2). The difference is exactly D(a,b). The same subtraction
works for the parity of the first hitting time. This proves all
the rank bounds. The row and column distinction also forces at
least 2^r states in deterministic one-way recognizers of the
indicator, in either reading direction.

Even the parity of the **count** of hits through sample 2r gives
the inner product of a,b modulo two. Its zero indicator has rank
2^r over fields of characteristic different from two. Indeed the
matrix of signs is a tensor power of the two by two Walsh matrix,
hence invertible. Adding its first column to all columns doubles
that column and leaves the column span unchanged. Divide by two.

## Producing exactly the desired hits

Use scale s=1 for the ordinary construction, s=2 for the even one.
The stride is 2s and the value sought is s. Put T=2s(2r+3).
Start a dense interval of length 2T+s with observation site at
zero-based offset T+s-1. Write offsets within this interval
**relative** to the observation site below.

Assign the adjusted label c=1+s everywhere, except that sites
-j for 1<=j<=r get labels c+s(1-a_j). Increase the label at the
very first site of the interval by s times the sum of a. This
fixes the total left mass. Designate holes at offsets t-1 for

    t = 4sj + s(1-b_j)    for j=1,...,r,
    t = 2s(2r+d)          for the final marker.

Set their occupancies to zero. At other sites use the label as the
occupancy, minus one immediately after each hole. Consecutive
holes are separated by at least 3s.

By the [rigid transport rule](ring-transport.md), every hole moves
left one cell per inverse step and swaps with the label on its
left. The occupancy discount immediately after a hole is maintained.
Indeed the local change around a hole is (u,0,v) to (0,u-1,v+1).
The observation is valid through time T by the radius-one rule
since the necessary initial interval is present on both sides.

The only way to see occupancy s is to have label c just after a
hole. This happens at the observed site only at the listed times
t. The jth hole to cross has by then displaced the label originally
at -j into the observed cell. To see the indexing, the observation
site itself was a hole one step earlier. The label immediately to
its left had crossed j-1 holes and moves right once more. This
label is c exactly when a_j=1, with c guaranteed at j=r+1. The
time is a sample exactly when b_j=1 or for the final marker.
This gives (1).

## Finishing the finite input

Prepend (16+s+p) followed by sixteen zeros, then append enough
zeros to bring width to total mass. Here p>=0 is arbitrary in
the first case and even in the second. Every positive entry of
the dense interval contributes at least one unit, and a hole is
preceded by an undiscounted label of at least two. Thus the
Catalan inequalities hold. Both colors vanish at the initial head.

For s=2 the dense interval starts at odd site 17 and has even
length. Each hole is also at an odd site, since the observed
site is even and t is even. Each pair starting at an odd site
within the interval is therefore odd-odd or zero-even. Together
with the even head and terminal zero this gives the staggered
[even sector](defect-front.md).

The final width is

    16+s+p + (2T+s)(1+s) + sr - (r+1)(2+s),

equal to 14r+40+p or 46r+92+p as asserted. Padding and both cuts
are fixed independently of the input bits and d. For the Dyck
cut this uses the compensating mass on the left.

Run `python -m unittest test_cell_clock` to check all choices
through four bit positions against ordinary inverse gates, including
the two cuts, all visits and both variants.
