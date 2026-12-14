# A critical native shift visible on every single collision edge

The [short-window condition](rank-spread-code.md#the-linear-time-case)
requires positive time entropy on **one unmarked collision bit**
in a stationary limit of packed windows. Even at mean density one,
with bounded integrated current and the native alternating
pair restrictions, that entropy can be positive. On the law below

* occupancies stay in \(0,\ldots,8\),
* the sum of currents across any edge in **any interval** has
  absolute value at most seven,
* every single unmarked collision bit has entropy rate exactly
  \(1/24\) bit per inverse step.

In fact every single edge determines the entire history. A
23-tick observation locates the phase of a code. Read one
independent bit per 24 ticks in the resulting frame. This is
a way to read the [native spatial transport](native-window.md#1-seven-bits-per-48-cells)
in time.

These properties alone cannot rule out the required entropy
on even packed laps. Realization as a limit of **packed**
windows is open. We give an obstruction with finite erodible
inputs below.

## Four temporal word pairs

Use the infinite inverse dynamics with flux
\(f(x,y)=x[y=0]-[x>0]\). At cut j use a height \(H_j\)
strictly before site j, so that
\[
       x_j=1+H_{j+1}-H_j,\qquad
       H_j(t+1)-H_j(t)=-f(x_{j-1}(t),x_j(t)).
\]
Let b be any two-sided binary message. Write \(j=4q+r\)
with \(0\le r<4\). Compute
\[
                   t-14q-r=24d+i,\qquad 0\le i<24.
\]
Use the digit at zero-based index i in row r, column \(b_d\)
as \(H_j(t)\).

| r | Zero | One |
|---:|---|---|
| 0 | 000012344444440000000000 | 000000122222220000000000 |
| 1 | 010123333333330101234567 | 010123111111112301012345 |
| 2 | 001222222222220012345666 | 001222121212122200123444 |
| 3 | 011111111111110123455555 | 011111111111111101233333 |

**Certificate.** At \(j=0,\ldots,3\) and \(t=0,\ldots,23\),
only \(b_{-1},b_0,b_1\) enter the height equation and the two
occupancies there. The [768 substitutions](rank_native_collision.py)
give the stated equation with both occupancies in \(0,\ldots,8\).
When \(j+t\) is even the pair \((x_{j-1},x_j)\) is
\((0,\text{even})\) or \((\text{odd},\text{odd})\), the native
[alternating sector](support-alphabet.md#two-ticks-at-even-width).
A displacement of four in space and fourteen in time leaves
all indices unchanged. A displacement of 24 in time simply
advances the message. This proves the equations everywhere.
Differencing the height equations gives the inverse update.
The integrated current bound follows immediately.

The plain collision bit \(M_j(t)=[x_{j-1}(t)x_j(t)>0]\) is
one exactly at a strict height increase. The first digits
of all the height words are zero. Thus in the very same
coordinates we have the following table for M.

| r | Zero | One |
|---:|---|---|
| 0 | 000111100000000000000000 | 000001100000000000000000 |
| 1 | 101110000000001011111110 | 101110000000011010111110 |
| 2 | 011000000000000111111000 | 011000101010100001111000 |
| 3 | 100000000000001111100000 | 100000000000000011100000 |

For each row concatenate any two words. Read 23 bits
starting at every i from zero through 23. The 216 different
results each specify exactly one pair \((r,i)\), by direct
enumeration. Length 22 fails. From the phase, each complete
24-word identifies its input bit. Knowing one whole edge
therefore gives both the phase and the message up to a
common renumbering. For any displacement u, substitute
\(q'=\lfloor(r+u)/4\rfloor,\ r'=r+u-4q'\). The code
coordinate at the other edge differs by
\(-14q'-r'+r\), so the heights and occupancies there are
determined as well.

## Stationary law

Take independent fair bits and translate space and time by
independent uniform offsets from \(0,\ldots,3\) and
\(0,\ldots,23\) respectively. The law is stationary under
both shifts, using the space and time translations of the
certificate and invariance under message translation.
The mean occupancy is one by the bounded height differences,
and the mean current is zero. No ergodicity assumption in
space is needed.

At any edge condition on the two offsets. A length-k
collision reading contains \(k/24+O(1)\) complete words
of its table row, each revealing a fresh independent bit.
The two partial words require at most two further bits.
Removing the conditioning changes entropy by at most
\(\log_2(4\cdot24)\) bits. This gives the claimed rate.
The full space-time law has the same time entropy since
the single edge recovers it.

## Many finite windows separated on a common interval of edges

For any positive m take \(n=18+864m\). Start a width-n
trajectory with a root pile of width 18 followed by \(18m\)
of the [48-cell spatial groups](native-window.md#1-seven-bits-per-48-cells),
numbered from zero. Each such row is erodible and lies
in a native sector by the spatial certificate. To check
the correspondence between tables, use for group g the
seven message letters
\[
                 b_{-7g-1},\ldots,b_{-7g-7}
\]
in this order in the spatial table. These give exactly
sites \(48g,\ldots,48g+47\) of the height construction at
time zero, by the 128 checks of the [tests](test_rank_native_collision.py)
at \(g=0\) and translation. At the two end cuts the height
is zero independently of the adjacent groups.

Vary arbitrarily the \(7m\) bits of groups \(8m\) through
\(9m-1\), holding the rest zero. Take the first \(k=336m\)
inverse ticks. Consider all \(48m\) edges
\[
              18+48\cdot9m \ \le j <\ 18+48\cdot10m .
\]
They see the infinite evolution by radius-one locality.
Their cones stay inside the spatial groups since even on
the right \(48\cdot8m>k\) sites are available.
Subtract 18 from j for the code coordinates. At each
of these edges the 24-letter readings for **every** variable
bit fit entirely in the k ticks. Indeed their concatenation
in code time occupies \([-168\cdot9m,-168\cdot8m)\).
To express this in actual ticks, add \(14q+r\) which lies
between \(168\cdot9m\) and \(168\cdot10m\).
Thus the readings at any one chosen edge distinguish all
\(2^{7m}\) inputs.

One can also match the edit-distance requirement on
\(W=k+n+1\) ticks by continuing each trajectory. For
all sufficiently large m choose at least \(2^{5m}\) of
the inputs so that every chosen edge in any one has edit
distance greater than \(\lfloor m/32\rfloor\) from
**every** edge in every other, even allowing the other
reading in the opposite direction. Here either direction
can use the first W ticks from the initial row, forward
or backward on its own cycle.

Indeed put \(d=\lfloor m/32\rfloor\). For any W-bit
word there are at most
\[
                     \sum_{i=0}^d {W\choose i}^2 2^i
\]
W-bit words within d edits by preserving a common
subsequence. Its logarithm in bits is at most
\(2d\log_2(eW/d)+d+O(\log m)<3m/2\) for large m.
For each fixed comparison input and each choice of two
edges and direction, at most this many other inputs
can violate the requirement by the injectivity just
proved. After the polynomial number of edge choices
the directed graph of violations has average undirected
degree below \(2^{2m}-1\). Greedily keeping a vertex
of minimum degree, or taking vertices earlier than all
neighbors in a random ordering, gives the claimed family
by the average degree bound.

These finite comparisons use different initial states.
They do not place all the windows on a common lap. Nor
does the stationary law imply costly counting on its
own. On a ring tiled by the spatial groups, fourteen
steps translate by four cells, so the period is at most
\(14n/4\) for a ring of n cells.

    python3 rank_native_collision.py
    python3 -m unittest test_rank_native_collision
