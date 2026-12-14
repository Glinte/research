# Independent cuts for replaying a strip

Consider a width-n packed lap in inverse time. At cut j before site j,
use prefix mass \(P_j\) and flux \(F_j(t)=P_j(t)-P_j(t+1)\). Take
\(B=2\) in general, or \(B=3\) for even width using the
[native alternating pairs](support-alphabet.md#two-ticks-at-even-width).
On an interval I of \(2n\) consecutive ticks, with periodic indexing, let

* \(N_j\) count ticks with \(F_j\ge B\),
* \(U_j=N_{j-3}+N_{j-2}+N_{j-1}+N_j\),
* \(C_j\) count maximal runs of \(F_j=-1\) of length at least B in I.

**Theorem.** Suppose each I admits two grids of cuts, both containing
0 and n, each with maximum spacing \(o(n)\). Require \(U_i=o(n)\) at
each interior cut of the first grid, with \(i\ge5\). Require
\(C_j=o(n)\) at each interior cut of the second. All bounds are
uniform. Then every prefix mass and every interval total has
\(\exp(o(n))\) distinct cyclic words of length \(2n+1\), uniformly
in its endpoints.

In particular it suffices to find **one grid per interval of
\(3n\) ticks with spacing \(o(n)\) and \(U_i=o(n)\)**. The two
bounds are separate, removing the product restriction from the
[interleaving argument](rank-native-interleave.md). Indeed extend
\(I=[a,b)\) to \(3n\) ticks for the first grid. For the second,
use the grid on \(I^*=[1-b-n,1-a)\) since
\(C_j(I)\le 1+N_j(I^*)\) by the
[reflected run identity](rank-native-mixed.md#counting-the-short-histories).
The grids can be disjoint in the interior. Dropping cut four, if
present, increases the spacing by at most four.

This controls the [short input A](rank-block-anchor.md). The
hypotheses on packed laps and the estimates at longer scales remain
open.

## Two causal decoders

Fix a strip \([i,j)\). Given its current piles, we will compute its
two boundary fluxes using auxiliary data from the window. The
[interior inverse update](local-history.md#1-enough-local-information)
then advances the strip by one tick. At an exterior use flux zero.
Internally the formula is
\[
             F_h=x_{h-1}[x_h=0]-[x_{h-1}>0].
\]
The construction works on arbitrary intervals of k ticks and does
not use reflection.

### Right boundary

Supply one initial bit \([x_j>0]\), the initial parity of j plus
time, and the endpoints within the window of each long collision
run **and any run meeting the final tick**. This last extra run
allows for clipping through a longer collision.

If \(x_{j-1}=0\), right support persists and flux is zero. For
\(x_{j-1}>0\) with right support absent, flux is \(x_{j-1}-1\)
and next right support is the positivity of this value. Otherwise
a collision gives flux \(-1\). Site \(j-1\) stays positive on
the following tick, so right support persists exactly if the
collision run continues.

On a listed run its end is given. Every other run has length one
for \(B=2\). For \(B=3\) a collision run can end only when j plus
time is even. Otherwise on the next tick the pair at j must be
\((0,\text{even})\) or \((\text{odd},\text{odd})\), incompatible
with positive left pile and absent right support. Thus a short
unlisted run ends at the first tick with even parity. This works
also on a run clipped on the left. The right decoder uses only
the current last pile, its own state and the supplied data.

### Left boundary

The input bit here is \([x_i>0]\), available from the strip.
On every window the left flux can be specified by at most
\[
                         350(1+U_i)
\]
consecutive pieces. A piece supplies its length and either a
constant flux or one of at most 504 initial vertices. The vertex
determines the flux online from the input bits through the current
tick, even if future input bits depend on earlier outputs.

Use the following caps on consecutive piles ending at site \(i-1\).

| B | Caps | Vertices | Edges | Components | Ordered pairs checked |
|---:|:---|---:|---:|---:|---:|
| 2 | 2,2,2,2 | 162 | 328 | 105 | 460 |
| 3 | 4,3,3,3,3 | 504 | 820 | 325 | 1520 |

A vertex stores these piles, the input bit and, for native rows,
the parity of the first site plus time. Check all native pairs
inside the piles, and compatibility with the final input bit.
Use the [local graph transitions](rank-native-drift.md#proof-by-a-bounded-potential).
The next input bit must persist if the last pile is zero. With
positive last pile and absent input it becomes the indicator
that the pile exceeds one. Otherwise either bit is allowed.
Apply the inverse update to all recorded piles, allowing any
left neighbor between zero and one plus the first cap and
respecting the native pairing when required. For a positive
first pile only the neighbor's support matters. For a zero
first pile a larger neighbor violates the cap in the next row.

Restrict transitions to stay within each strongly connected
component. In the [finite check](rank_native_boundaries.py),
begin with all pairs \((u,u)\) and close under taking one such
transition in each copy to vertices with equal input bits.
The table gives the size of this closure. At every reached
pair the two outgoing flux values at i agree. Thus on a piece
staying in one component, the initial vertex suffices. Keep all
possible current vertices matching the input so far and read
their common flux. A bounded path visits each component at most
once, so needs at most 325 pieces. The fifth pile in the native
graph costs no extra release count.

To see the last assertion and handle uncapped rows, mark each
tick having a counted release on any of the four cuts. Use one
constant piece per marked tick. In each remaining interval use
the graph until the first cap violation. A violating pile stays
at least as large while its right neighbor is positive. If the
neighbor is empty it releases all but one unit. At any of the
last four piles this would be a marked tick. At the extra native
pile the release would transfer at least four units, exceeding
the next cap. Hence after the first violation there is always a
violating pile, and one can follow it with at most one move.

On a stretch of stays the outgoing cut of this pile has flux
\(-1\) throughout. Two successive collisions there force a
collision one cut farther right on the first tick, since
otherwise the shared site would empty. Thus at distance h
all but the last h ticks of the stretch also have flux \(-1\).
Accounting for at most four ticks before a move, the move itself,
and three ticks after, at most eight ticks of the violating
suffix differ from \(-1\). This takes at most 17 constant
pieces. Together these bounds give the stated 350.

## Counting words and locating an obstruction

Let m bound both spacings, and r bound the two costs on their
respective grids. For a prescribed internal cut h take the nearest
first-grid cut \(i\le h\) and nearest second-grid cut \(j>h\).
Then \(j-i\le 2m\). Supply their positions, the initial \(P_i\)
and the initial strip. There are at most
\[
                (n+1)^3\binom{n+2m}{2m}
\]
choices. The replay determines the entire history of \(P_h\),
since the left flux advances \(P_i\).

For k ticks the left code has at most
\[
  \sum_{q=1}^{\min(k,350(1+r))}
     \binom{k-1}{q-1}505^q\binom{n+k+q}{q}
\]
possible values. Encode lengths and vertex or constant tags.
For each constant piece encode one nonnegative value \(1+F_i\),
padding vertex pieces with zero. The sum is at most \(n+k\)
by telescoping over all ticks. The right code has at most
\[
                  4\sum_{u=0}^{\min(k,r+1)}\binom{k}{u}^2
\]
possibilities by recording the ordered starts and ordered ends.
For \(k=2n\) all three counts have logarithm \(o(n)\) when
\(m,r=o(n)\). Subtraction gives the interval result.

More precisely, suppose one interval total has at least
\(2^{\epsilon n}\) words of length \(2n+1\) for fixed
\(\epsilon>0\). At one endpoint h there are at least
\(2^{\epsilon n/2}\) distinct prefix words. For sufficiently
large n, choose constants \(\delta,\rho>0\) small enough that
the product of the three bounds with
\(m=\lfloor\delta n\rfloor, r=\lfloor\rho n\rfloor\) is
less than \(2^{\epsilon n/3}\). These bounds apply whenever
one eligible boundary of each kind is available within m of h.
Consequently on exponentially many windows I the **same one**
of the following holds.

* At every cut in \([h-m,h]\), \(U_i(I)>r\). Omit indices
  below five.
* At every cut in \((h,h+m]\), \(C_j(I)>r\), hence
  \(N_j(I^*)\ge r\).

The missing boundary cannot be within reach of its exterior,
so the resulting band has linear length. Disjoint windows,
even after adjoining their reflected enlargements across
different starts, cost only a polynomial factor by greedy
selection. In particular a **single common band of linear
length** has linear four-cut release counts on each of
exponentially many disjoint \(3n\)-tick windows. Use \(I^*\)
in the second case and extend I before greedy selection in
the first.

Run the certificate and the [packed replay tests](test_rank_native_boundaries.py)
with

    python3 rank_native_boundaries.py
    python3 -m unittest test_rank_native_boundaries
