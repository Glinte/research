# Additive summaries of the paired tape at a single width

Consider just the two even sectors at width \(n=2m\), in the
[paired tape](paired-layers.md) coordinates. Each row partitions
sites into bonds. Write \(z_i=(x_i,y_i)\) for bond i from left to
right. On either phase p form a summary

\[
   Q_p(z)=\sum_{i\in\mathbb Z}
          h_{p,i\bmod d}(z_i,\ldots,z_{i+r-1}),
   \qquad h_{p,j}(00,\ldots,00)=0.
\]

The tables can be different at each width, and their values can be
in any abelian group, including an arbitrary product of such groups.
Zero padding is understood. We can also add a constant per phase.

**Theorem.** Suppose \(m\ge 8r+2d+12\). If the summary at the next
row is determined by the current summary and phase, on **all**
2-Dyck tapes of this one size in both phases, then the summary is
constant within each phase. In fact, after removing constants, its
formula on every finite binary string is a phase-dependent multiple
of the number of ones. The update functions can be arbitrary.

In particular this rules out conserved local charges of sublinear
range and sublinear spatial period in this compressed model. It also
applies to a whole vector of such features with a common spatial
period. It does not cover canonical-only identities, distinguished
boundary terms, or arbitrary postprocessing that discards some of
the information in the local sums before applying an update.

The [ordinary autonomy theorem](local-autonomy.md) concerns all
Catalan rows and tables shared across widths. The sector restriction,
retiming and width-dependent tables here require a different proof.

## A row and a test using two copies

Let \((h_i,g_i)\) be the bits on the old bond just after the swaps.
Choose the indexing of the next row so

\[
   (g_i,h_i)=
     \begin{cases}
       (x_i,y_i) & z_{i-1}\ne 00,\\
       (y_i,x_i) & z_{i-1}=00,
     \end{cases}
   \qquad (x'_i,y'_i)=(g_i,h_{i+1}).
\]

A global shift of the new bond indices only changes the residue
labels. Given the desired pairs \((g_i,h_i)\), the inputs are
recovered from left to right since every old bond keeps its
occupancy. A row is a bijection between the two 2-Dyck domains.
Consequently the two finite sets of attained summary values
surject onto each other. Equality of summaries is preserved in
**both** directions.

Write \(Q,Q'\) for the two tables summed on arbitrary finite
strings before and after this row. Given four strings \(w_{ab}\),
\(a,b\in\{0,1\}\), put

\[
        DQ=Q(w_{00})+Q(w_{11})-Q(w_{01})-Q(w_{10}).
\]

For strings supported on a common interval of at most \(r+2\)
bonds with equal total mass on the two diagonals,

\[
           DQ=0 \quad\Longleftrightarrow\quad DQ'=0             \tag{1}
\]

where the right side uses their row images. The interval can
begin in any residue class.

Indeed, use an interval of \(l\le r+2\) bonds. Make one tape with
the two diagonal strings and another with the other two, in the
same slots. Prepend the same packed head of
\(H=m-|w_{00}|-|w_{11}|\) ones, with bars counting ones. Choose
the first slot at the first bond of the prescribed residue whose
left site is at least \(H+2r+1\). Choose the second at the first
bond of the same residue with at least r empty bonds after the
first slot. There are also at least r empty bonds after the head.

The last site used is at most \(H+4r+4d+4l-3\).
Since \(H\ge m-4l\ge 2r+2d+2l\), this is at most \(3H\).
Thus every mark of either slot has site at most three times its
zero-based rank. Both tapes are legal. After a row each slot has
expanded by at most one bond toward smaller indices, leaving at
least \(r-1\) empty bonds between components. The components
therefore evolve independently and the sums add separately on
both sides of the row. Cancelling the common head proves (1).

## Removing a bond from the range

Assume the current range is \(s\ge2\), initially \(s=r\), and
put \(j=s-1\). Test a mixed difference by independently varying
one bit in bond 0 and one bit in bond j, with the intervening
data fixed. Only a single window can see both, so exterior bits
do not matter. The following three steps each apply to both
phases. In (1) every input family below uses independent choices
on disjoint sets of bonds, hence has balanced mass.

1. **Vary the first left bit.** In the output, the mixed difference
   for \(x'_0\) and either bit of bond j is zero. To see it, fix
   input \(z_0=(0,1)\) and toggle occupancy of bond \(-1\).
   This toggles \(g_0\) while leaving all later controls the same.
   Specify all desired \((g_i,h_i)\) from bond 1 through \(j+1\),
   with \(g_{j+1}=0\), and invert them. The second choice changes
   inputs only at j or later. No length-s input window sees it
   together with bond \(-1\). In the output any changes strictly
   before 0 are also too far away to contribute. Apply (1).

2. **Vary the two right bits with \(x'_1=1\).** Set input bond
   0 empty and bond 1 equal to \((a,1)\). This gives
   \(y'_0=a,\ x'_1=1\). Specify \(h_{j+1}=b,\ g_{j+1}=0\)
   and the other output bits as desired. Bond 1 stays occupied,
   so the first input variation affects only \(x_1\). The second
   affects one bit of bond \(j+1\). Their mixed difference vanishes
   by step 1 applied to the input phase. Thus the output difference
   for \(y'_0,y'_j\) vanishes by (1). We used \(x'_0=0\), and
   step 1 makes this difference independent of \(x'_0\).

3. **Vary the first right bit without restrictions.** Work in the
   input, with \(x_0=1\) allowed by step 1. Put a mark in bond
   \(-1\) and leave all bonds after j empty. Toggle \(y_0\) and
   either bit of bond j. In the output the first choice changes
   only \(y'_{-1}\), leaving \(x'_0=1\). The second changes either
   \(x'_j\), too far away to interact, or \(y'_{j-1}\), covered
   by step 2 shifted one bond to the left. Apply (1) backwards.

All individual endpoint bit differences vanish, so the same holds
for arbitrary changes of the two end bonds by telescoping. For each
table, its value on a window equals the sum of the values obtained
by clearing each end separately, minus the value with both ends
cleared. This represents the same sum on every finite word with
range \(s-1\), retaining period d. Repeat to reach range one.

## The two staggerings force equal weights

With range one, set \(z_{-1}=(1,0), z_0=(a,1), z_1=(0,b)\)
and all other bonds empty. The input mixed difference vanishes.
The only varying output is \(z'_0=(a,b)\), so each output table
splits into separate weights on its two bits by (1).

Next use \(z_{-1}=(a,0), z_0=(b,0)\) and zeros elsewhere. Again
the input mixed difference vanishes. The b mark goes to
\(y'_{-1}\) or \(x'_0\) according to a. Thus these two weights
agree. This works at every index in both phases. Each summary
assigns equal weights to the sites of every **opposite-phase** bond.

Finally compare a single mark on \(y_{-1}\) with one on \(x_0\),
using two empty strings to complete (1). Their input weights agree.
The output weights, constant within each old bond, must therefore
agree across consecutive old bonds as well. This gives just one
weight per phase, as claimed.

## Sampling less often

Suppose one phase admits a deterministic update after k rows for
even k. At that phase take the vector of summaries at offsets
\(0,2,\ldots,k-2\), and at the other phase take that same vector
starting one row later. The vector updates autonomously every row
by copying or shifting and appending the given k-row update. Each
new bond reads only three consecutive old bonds. Hence the vector
is still an additive periodic local summary of range at most
\(r+2(k-1)\). The theorem with this larger range applies. In
particular, sampling every sublinear number of rounds cannot
restore a nonconstant autonomous summary when r and d are also
sublinear.

Run `python3 -m unittest test_paired_autonomy` to check the endpoint
identities at \((r,d)=(2,1),(3,2),(4,1)\) and the last bond at
\(d=1,3\). The tests place both diagonals on legal tapes at the
stated size bound, run actual paired rows, and compare the integer
coefficients of the table entries for both phases and every residue.
