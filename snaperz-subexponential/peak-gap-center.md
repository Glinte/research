# Exactly one opposite head block, including at excess mass

Take ordinary width \(k\ge3\), mass \(m\ge k\), root
\(R=(m,0^{k-1})\), and primitive root period \(p\). There is
**exactly one nonroot state** on this cycle of the form
\[
 Y=(a,0,z),\qquad A D z=z.
\]
Write \(e=m-a\). Its phase \(t\) from the root and period obey
\(2t=p+e\). All other head blocks form pairs with
the same starting head and first gap. Consequently the maximal
possible internal gap \(k-1\) occurs **if and only if** all of
\(z\)'s mass is in its final cell. In that case this happens at
only one phase, and the [portal](peak-gap-portal.md) occurs if
and only if \(e=m-k+1\).

The [isolated-head argument](depth-surgery.md) gives uniqueness
for large initial gaps. Here [creation and head/run
reflection](reflection-order.md) allow any positive number of
zeros after the head. Existence uses the parity of the number
of head blocks.

## Reflection of the head blocks

Take a head block to start at a state with second cell zero.
This means the previous head was one. At any positive head \(a>1\)
the first gate instead leaves a positive carry at the second
cell, which remains positive through the sweep. Conversely after
a head one the second cell is zero. Thus from \((a,0,z)\)
the block has length \(a\), with heads \(a,a-1,\ldots,1\).
Here \(a\ge2\) by the second prefix inequality.

For \(J\) the injection map, the [all-mass creation
identity](family-reversal.md) gives
\[
 D(a,0,z)=(1,J^{a-1}(0,A D z))
          =A^{a-1}(a,0,A D z).
\]
Indeed \(D(0,z)=(0,Dz)\) and the first injection into
\((0,0,Dz)\) gives \((1,0,A D z)\). Each further injection
keeps the head one and injects on the tail. Therefore \(D\)
maps the whole block backwards onto the block starting at
\(C(a,0,z)=(a,0,A D z)\). This is within the root lap since
\(D R=A^{m-1}R\) and \(D A=A^{-1}D\). It preserves the
starting head and the gap to the second positive cell, since
both \(D\) and \(A\) preserve the position of the first unit
in \(z\).

Number the block starts from zero at the root, modulo their
count \(B\). Reflection fixes the root block and takes \(j\)
to \(-j\). To see that \(B\) is even, use the [two-cell
kernel](unimodal-return-kernels.md). Its section consists of
states starting \((H,0,0)\), \(H\ge3\). A return first drains
the head through one, reaching \((1,1,u)\) with \(u\) a
positive-headed word. The next three heads are \(2,1,v_0+2\)
with \(v=A u\), the last beginning the next return.
Thus each such section interval has two head-one states, and
so contains two block starts, counting its start and excluding
its end. This also applies at \(k=3\).

There is therefore one more fixed block, numbered \(B/2\).
This gives \(Y\) and the pairing of every other block.
The times from \(R\) up to \(Y\) and from \(Y\) back to \(R\)
differ by \(m-a=e\) by summing the paired block lengths.
Hence \(2t=p+e\).

To span the wall, a gap requires positive occupancies at sites
zero and \(k-1\) and no interior mass. This forces a block start
with its tail fixed by \(A D\), since a pile in the last cell
stays there. The stated test follows. More generally **every**
block start with only one nonempty tail cell, in any position
and with any mass, must be \(Y\) when the pile is immobile
under \(A D\). In particular all starts with one or two units
in the tail must be \(Y\), by the two-particle calculation in
[depth surgery](depth-surgery.md).

## The first part of the center

For a dyadic kernel \(K<k\), let \(N_K\) count returns to its
section of \(K\) zeros after a head \(H>K\). Then \(B=c_K N_K\)
with the following constants.

| \(K\) | \(c_K\) | Time \(s_K\) from the singleton prefix | First \(K\) cells of \(Y\) when \(N_K\) is odd |
|---:|---:|---:|---|
| 2 | 2 | 1 | \(2,0\) |
| 4 | 4 | 3 | \(4,0^3\) |
| 8 | 8 | 9 | \(6,0^4,1,1,0\) |
| 16 | 112 | 219 | \(14,0^9,2,0^5\) |

Indeed the first \(H-1\) sweeps reach the singleton prefix
without a further block start. During the autonomous singleton
evolution the prefix is independent of the suffix. During
the \(K\) final collision sweeps the additional payload on the
strictly descending pile changes only its positive magnitude,
so does not affect the zero tests. The table therefore needs
only a suffix of one singleton. Here is a finite reproduction.

    t = 0
    x = (1,) * (K + 1)
    times = []
    while x[0] != K + 1:
        if x[1] == 0:
            times.append((t, x[:K]))
        x = sweep(x)
        t += 1
    c = 1 + len(times)
    s, prefix = times[c//2 - 1]

The extra one in \(c\) counts the section
start itself. If \(N_K\) is even, the opposite block is at a
section start, so \(Y\) has head \(>K\) and \(K\) zeros after it.
If \(N_K\) is odd, it is the halfway block within the middle
section interval, exactly the table entry. In particular at
\(k\ge17\) its head is either fourteen or at least seventeen.
These alternatives are valid for every excess mass.

## All-mass tests at classified walls

For \(k=K+2\) or \(K+3\), use the [residual
reflections](peak-gap-kernel.md). Every state with a full gap
belongs to that section. The conjugations on its tail fix a
pile at the wall. It suffices to look for such a nonroot state
in at most six residual returns. At \(k=K+2\), writing
\(M=m-K\), the terminal mass at that state is
\[
 M-1-((-q)\bmod M),
\]
where zero means no full gap. At \(k=K+3\) take the first
positive iterate of the diagonal with larger endpoint \(h-1\).
The terminal mass is \(h-3-i\) at its smaller endpoint \(i\).
This again gives zero when this is the root.

The remaining cases below never span the wall. The finite
certificate uses the existing [affine head-block
trace](weighted-return-variants.md) on large masses.

| Width | First mass covered by trace | Block count on trace |
|---:|---:|---:|
| 8 | 9 | 8 |
| 9 | 9 | 8 |
| 13 | 22 | 112 |
| 14 | 41 | 64 |
| 17 | 17 | 112 |

On each nonroot block start the sum of the interior cells
is affine in \(m\), positive at the first displayed mass and
of nonnegative slope. This is checked on every displayed trace.
Below the threshold, checking the ordinary laps gives no
exception. Together the formulas cover all masses at widths
3 through 11, 13, 14, 17, 18 and 19.

The [implementation](peak_gap_center.py) includes the certificates,
the constant-operation test at these widths and a general counter.
The counter uses the weighted section return until the first
nonroot fixed tail. The time \(t\) then gives \(p\) by subtraction.
On the diagonal, for even \(p\) take \(e/2\) inverse sweeps to
read the physical midpoint bit. The half traversal uses \(B/2\)
section steps with \(O(k^3)\) arithmetic operations per step by
[binary-mass reflection](binary-mass-retiming.md). No
subexponential bound on \(B\) is proved here.

Run `python -m unittest peak_gap_center_test` to verify the traces
and compare the center rules with ordinary laps.
