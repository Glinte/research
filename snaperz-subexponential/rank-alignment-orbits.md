# A six-step rank word forcing separation on the scale of a full lap

For a Catalan input, measure the [separation scale](rank-separation.md)
L on its first primitive lap from that input. Use the adjacent-pair
definition of W. There is a fixed **native width-36 prefix** with
the following property. Append any Catalan suffix of primitive
period q. The new period is \(p=\operatorname{lcm}(18,q)\), and
the least scale for rank 23 alone is exactly
\[
              L_{23}=\left\lfloor\frac{p/6-1}{2}\right\rfloor.
\]
Thus the full scale is \(\Theta(p)\), since radius p excludes
all edges. In particular

* At every sufficiently large width there are Catalan inputs with
  \(W=O(n^2\log^4 n)\) and \(L=2^{\Theta(n)}\).
* At every sufficiently large even width there are inputs in the
  [two even sectors](defect-front.md) with occupancy at most seven
  throughout and \(L=\Omega(n^{23/5})\).

The prefix has a permanently empty last cell. These products are
outside the [erodible class](periodic-contact-transfer.md).
A separate **erodible native example has least scale five** at
width 30. Both constructions lie outside the packed orbit. The
product rules out bounding L by a constant from the even-sector
rank rules alone. A large L is a limitation of the sufficient
bound on the counter's work. It gives no lower bound on that work.

## A finite closing calculation

Use the following occupancy word, padded by eighteen zeros.

    1 5 1 3 3 1 0 4 1 3 1 3 0 2 1 1 5 1

The [finite check](test_rank_alignment_orbits.py) iterates the
ordinary cell sweep for eighteen steps. The word is Catalan, starts
in the aligned even sector, never exceeds occupancy seven and has
last cell zero throughout. Its first return is at step eighteen.
Let X, Y, Z be positions of one-based ranks 22, 23, 24. Take
\(A(t)=[X(t)=Y(t-1)=Y(t)]\) and
\(B(t)=[Y(t)=Y(t-1)<Z(t-1)]\). The same check gives

| i modulo 3 | Y at times \(6i,\ldots,6i+5\) | Marks at \(6i+1,\ldots,6i+6\) |
|---:|---|---|
| 0 | 10 10 10 10 9 9 | B . . . A . |
| 1 | 10 10 10 10 9 9 | A A A . A . |
| 2 | 10 10 10 10 9 9 | . . B . A . |

The word can be found by prescribing the six Y positions and
searching for period-eighteen paths on each side independently.
Apply the [rank gate](rank-history.md#result) to ranks 1–22 with
the old Y as right neighbor, and to ranks 24 onward with the
new Y as left neighbor. On the left require gap \(Y(t-1)-X(t)\)
equal to one at a decrease of Y, zero at an increase and either
zero or at least two at a stay. On the right require a split
\(Z(t-1)>Y(t-1)\) at each increase. Two such paths agree at
the missing gate exactly when their A and B masks are disjoint.
The first ten cells of the displayed word supply the left side.

When a suffix is appended, the joining gate always sees a left
zero after the prefix sweep. The two words therefore evolve
independently, proving the period formula and preserving the
table. Native alignment is preserved if the suffix also starts
in the aligned sector.

## The exact scale

Partition the p transitions, including the closing one, into
\(m=p/6\) consecutive six-step blocks. Measure separation only
on transitions \(1,\ldots,p-1\) as in the counter. At integer
scale \(s\ge1\) an edge of shift d requires two identical
Y words of length \(2sd+2\), starting d apart. Shift one is
impossible since it would require at least five consecutive
equal positions. For \(d\ge2\) the length is at least six.
The six cyclic rotations are distinct, so d is a multiple of six.

Every endpoint must therefore lie in a block with index
\(s\le i\le m-1-s\), indexed from zero. At each offset
1 through 5 all occurrences in these blocks are connected,
since consecutive ones have the required radius \(6s\)
within transitions 1 through \(p-1\). Edges preserve the
offset and offset 6 carries neither mark.

If \(m-2s\ge3\), the interior blocks contain all three phases
and offset 1 connects B to A. If \(m-2s=2\), then m is even
and divisible by three. The two interior phases are 2 and 0.
Neither has an A on a high stay, and offset 5 never has B.
Fewer than two interior blocks preclude edges. Thus the
least successful scale is \(\lfloor(m-1)/2\rfloor\).

## Choosing the suffix

For general widths take the [silent products](local-history-products.md)
at width \(n-36\). The suffix period is exponential. Each
independent block, including the displayed prefix, has period
\(O(n\log^2 n)\). Since ranks stay within their blocks, each
adjacent pair has period at most the product of two such bounds.
This bounds the number of distinct factors at every length
and proves the estimate for W.

For even widths take the [labelled divider cycles](divider-growth-labels.md)
on r digits. The [physical realization](frontier-divider.md)
has width \(12(r+1)\), period \(\Theta(r^{23/5})\), occupancy
at most six and a phase in the aligned sector. To fill out n,
insert silent aligned padding between the prefix and divider.
The same finite check verifies these two words.

| Word | Period | Maximum occupancy |
|---|---:|---:|
| 1 1 3 1 0 0 | 6 | 4 |
| 1 1 1 3 1 1 0 0 | 8 | 6 |

Choose r so that \(n-36-12(r+1)\) is even and between 12
and 22 inclusive. Every such remainder is a sum of sixes and
eights. Thus \(r=n/12-O(1)\). Distinct divider cycles give
distinct cycles by projection, so this also supplies at least
\(3^{n/12-O(\log n)}\) native cycles with the claimed scale
at their specified starting phases.

## Keeping erodibility

The same search on a finite interval, with the two sides allowed
to continue in the ordinary sweep after the prescribed Y ends,
gives the following aligned word. Append twelve zeros.

    3 1 0 0 1 5 3 1 0 4 1 3 3 1 0 2 0 2

Its primitive period is 6,064. The [check](test_rank_alignment_orbits.py)
finds that every rank j reaches \(j-1\), proving erodibility by
the [prefix contact theorem](periodic-contact-transfer.md). The
occupancy never exceeds sixteen, excluding the packed phase.
At rank 23 the positions at times 2 through 57 agree with the
word \(12,12,12,12,11,11\) repeated from time zero. We have
A at time 27 and B at time 33. Their inclusive radius-24
transition neighborhoods coincide, ruling out scale four.

For the upper bound, check every rank at scale five. Keep all
edges with shifts one through five. Also join every pair of
identical full radius-30 transition neighborhoods. This includes
every edge of larger shift, which requires at least that radius.
Even these enlarged components separate A and B on the entire
lap. Whether erodible native examples allow unbounded L remains
open here.

Run the certificates and the comparison with literal component
construction on three products from the project directory.

    python3 -m unittest test_rank_alignment_orbits
