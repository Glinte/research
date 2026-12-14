# Linear equations on directed reflection paths

An exact counter can leave **all other paths freely scaled**. It
needs neither a candidate period nor a test for membership in the
packed orbit. The equations are linear even over the ring
\(\mathbb Z/2^b\), so a successful computation at reduced precision
also certifies low bits of the answer.

Take an integer weighted automaton reading the n particle gaps
of a Catalan row. It may use the rank and the total of preceding
gaps at every letter. Its final state vector is the feature list
\(\phi(x)\). Write D for the largest number of coordinates in
any intermediate or final vector space.

**Theorem.** From n and the transition tables one can decide whether
the four functions below exist as linear combinations of \(\phi\),
and if so recover a witness and the exact packed count, in polynomial
bit work in n, D and the table size. For the full count take
\(b=2n+1\). A uniformly constructible family of successful tables
of subexponential size would suffice. The existence of such a
family remains open. A [locality bound](path-locality.md) rules
out sums of interactions of sublinear order on Dyck bits or prefix
parities.

## A directed walk

The [two rank layers](facilitated-sweep.md) U and V are
involutions. U contains the last gate when \(n\ge2\). The packed
root \(r=(0,\dots,0,n)\) in gap coordinates has \(Vr=r\).
At \((x,L)\) with \(L\in\{U,V\}\), stop if \(Lx=x\).
Otherwise take a step to \((Lx,\bar L)\) with the other layer
selected. Put
\[
   w_L(x)=[L=V][x_n=1],
\]
where the gaps are numbered from one. From \((r,U)\) there
are \(p_n-1\) steps, then the stopping value w equals
\(\epsilon_n\), by the idle-layer clock. This includes width one.

Seek four functions \(f_U,g_U,f_V,g_V\) satisfying \(g_U(r)=1\)
and the equations
\[
\begin{array}{ll}
 g_L(x)=g_{\bar L}(Lx),\quad
 f_L(x)=2g_L(x)+f_{\bar L}(Lx) & (Lx\ne x),\\[2pt]
 f_L(x)=w_L(x)g_L(x) & (Lx=x).
\end{array}
\]
Every solution satisfies
\[
                    f_U(r)=2(p_n-1)+\epsilon_n.                 \tag{1}
\]
Indeed g stays one along the walk and the f equations telescope.
Reducing (1) modulo \(2^b\) still gives the exact answer when
\(b=2n+1\), since \(p_n\le C_n<4^n\). The least significant bit
gives epsilon. Halving after removing this bit and adding one
gives p. The physical count is \((1+\epsilon_n)p_n-n+1\).

Every vertex has at most one predecessor and \((r,U)\) has
none. On each directed path pick g independently and take f
to be g times twice the remaining length plus g times the
endpoint value w. In particular the return direction of the
packed path has a separate free choice. On closed walks one may
set both functions to zero. Thus full function spaces always
succeed. In contrast with [clock isolation](invariant-score-counting.md),
there is no bound required on the size of g away from the packed
walk. The readout is one evaluation.

## Compiling a whole layer

Run the following construction twice, once for each L. Process
the input in the disjoint pairs of the layer, with singleton
gaps at uncovered ends. A pair \((0,c)\), \(c>0\), becomes
\((1,c-1)\) and vice versa. Every completed block therefore has
the same total mass on both tapes. Try all next blocks whose
prefix totals stay at most the ranks and insist on total n at
the end. Keep the rank, the total so far, a flag for any changed
pair and, at the end, whether the last input gap is one.

At each such entry keep generators for the span of the **paired**
vectors on the input and its image, a direct sum of dimension at
most 2D. Each block acts linearly and depends only on the entry
and the chosen block. Propagating the generators and combining
their images therefore gives precisely the next span by
induction. At the end take the indicated equations on the
generators for each pair of flags. Each equation is linear in
the paired vector, so this imposes all the desired constraints.
The separate normalization uses the known root. The number of
entries, possible blocks and generators per entry are all
polynomial in n and D.

### Nonunit coefficients

Pivot at the largest nonzero coordinate of each incoming row.
Normalize that coefficient to a power of two by multiplying by
a unit. If another row already has this pivot, keep the smaller
power and subtract a multiple to clear the pivot of the other
row. Continue on strictly smaller coordinates. These operations
preserve the span, and there is at most one row per pivot.
This suffices for intermediate tables. The triangular list need
not supply a membership test by ordinary field elimination.

For solving, place the right hand side in a final coordinate
below all variables. Process pivots from largest to smallest.
For a pivot \(2^a\), insert \(2^{b-a}\) times its row into the
smaller coordinates. It enforces exactly the divisibility by
\(2^a\) needed when solving for that variable. Any new pivot is
strictly smaller, so each column is processed at most once.
A nonzero row reduced to just the right hand side proves
infeasibility. Otherwise solve in reverse order, setting free
variables to zero. Every required division is possible by the
inserted equations. All arithmetic has polynomial bit cost.

## Checks

Run `python3 -m unittest test_path_potential`. The
[solver](path_potential.py) is checked against exhaustive congruence
systems, both literal layer spans, direct verification of individual
equations at several precisions and the scalar period and pulse
counts through width nine. The full prefix dictionary in those
last comparisons is exponential.
