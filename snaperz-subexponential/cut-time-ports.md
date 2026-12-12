# Three ports per ordinary arch in the reflection graph

In the [restricted walk](cut-time-threshold.md) for native even
width, all rows outside the columns can be contracted in one
operation per entry into an ordinary arch. If the arch has length
2L, its wiring depends only on **L modulo three**. The weight
uses one integer division. Fixed edges in the contracted chain
also give the actual reflection centre without opening the chain.

The [algorithm](cut_time_ports.py) applies this rule at every
rank in the packed counter. It still has to follow the contacts
between the columns. Their total number is not bounded here.

## The rows to eliminate

Use the graph on E_m for width m+2 from the restricted walk,
changing coordinates by sigma at width m. Thus I_m becomes Q_m
and J_m becomes P_m=sigma J_m sigma^(-1). At width m-2 write
x for a vertex and put

    H=H(x),     s=sigma x,     L=L(s),     z=I_(m-2) x.

Then H(z)=H, sigma z=Q_(m-2) s. Between the columns consider
the rows

    F(x,k) = pile(A^(2k) s, H+1),           0 <= k <= L-2.        (1)

These are all native with core at a site at most H-1. Whenever
it is at H-1 it is about to descend, since the arch does not
end there. Thus they are outside the columns. Conversely any
y=pile(u,r) outside the columns has b(u)<=r-2, with a U required
next in case of equality. If the core orbit ever reaches r-1,
the previous visit to r-1 determines uniquely the opening U and
hence x. The parity of the gap gives the even time in (1). The
next visit to r-1 is more than one step away, giving k<=L-2.

If the core orbit never reaches r-1, the rows are in components
disjoint from all columns. On such rows sigma acts by A^2 on
the core, J_m by K, and Q_m by K A^2. Indeed the separated double
pile makes a D followed by a U, and K_m samples the smaller core
two ticks later under its own K. Thus P_m Q_m acts by A^6.
This argument includes reflected core orbits, which have the
same maximum. A packed component contains a column, so cannot
meet this exception.

## The port pairing

For each x use three ports, located as follows.

| Index | Row in E_m | First edge into the chain |
|---|---|---|
| 0 | O(x)=sigma C(J_(m-2) x,b(x)) | Q_m |
| 1 | C(x,H) | P_m |
| 2 | C(x,H+1) | P_m |

When L=1 the row O(x) coincides with C(z,H+1). The two port
labels are joined with zero edges in this case. Otherwise O(x)
is F(x,0). After passing through the isolated rows in (1) the
opposite port is

    (x,i) -> (z, j),           j = (L-2-i) mod 3.                  (2)

The full chain has 2a isolated rows, with

    a = floor((L+1-i)/3).                                         (3)

If x=z and i=j the chain reverses at a fixed edge. The half path
has exactly a isolated rows through that edge.

Here is a direct proof. From a column above its base, sigma
decreases the level by one. At the base C(x,b) it makes the
two-D lift and continues up to the first fall, producing O(Jx).
For F it increases k by one up to the end of the list, where
the next row is C(z,H+1). These identities follow from the
[upper profile](cut-time-threshold.md#restricted-matching) and
the fact that K sigma z=A^(2L-2) s at lower width.

On F the Q_m match is immediate. Its reflected core is K A^2
applied to the current core. Also J_m simply applies K to the
core. Hence

    Q_m F(x,k) = F(z,L-2-k),
    J_m F(x,k) = F(z,L-1-k)       for k>=1,
    J_m F(x,0) = C(x,H+1).

It follows that P_m F(x,k) for k>=3 is F(z,L+1-k).
For k=1,2 its image is the port of that index at x, by the
same identities and the action of sigma. Thus entering at i
the successive Q_m inputs are F(x,i), F(x,i+3), and so on.
The corresponding outputs at z run down from L-2-i by threes,
ending at j. This gives (2) and (3). For a=0 the same identities
give the short transitions directly. At L=1 they are the
identified ports 0,2 and the P_m edge between the ports 1.
At L=2 the P_m edges join 1 to 2. At L=3 the remaining P_m
edge joins 2 to 2. All statements allow a fixed edge.

## Charges and centres

Each F row contributes three units of the half-period weight
(1) in [the restricted walk](cut-time-threshold.md#the-release-graph),
except that F(x,0) contributes an additional 1+d(x).
Indeed a preimage by sigma usually has the same level, so its
initial D count is one. At F(x,0) the preimage has the initial
D count 2+d(x). Every isolated row contributes one terminal
visit if H=m-3 and zero otherwise. Use these charges once per
isolated row along the half path. The endpoint columns are
charged separately.

Suppose (2) fixes (x,i). Let v be the K_(m-2)-fixed centre of
the lower arch. The following two cases recover the far centre.

* For odd L the fixed edge is P_m. In the original J_m
  coordinates the fixed vertex is pile(v,H+1). Apply the
  [crossing centre rule](cut-time-threshold.md#constructing-the-actual-far-centre).
* For even L the fixed edge is Q_m at
  y=pile(A^(-1) v,H+1). Apply the motion centre rule with lower
  centre y, peak H+2 and half length one.

In fact for even L the middle Q_m input has k=(L-2)/2. For odd
L>=5 the middle P_m input has k=(L+1)/2, whose sigma preimage
has core A^(L-1) s=v. The short fixed P_m edges at L=1 and 3
have the same preimage by the short transitions above.

The algorithm skips a chain only when a>0 and its isolated rows
are strictly below the current height threshold. Their common
height is H+2 in the original coordinates. To test a>0 directly
requires only checking whether the lower arch returns in the
first 2i+1 ticks after its opening. The packed calculation has
no height threshold. To use the algorithm run

```python
from cut_time_ports import PortTable
answer = PortTable().count(36)
```

Run `python -m unittest test_cut_time_threshold test_cut_time_ports`.
The port tests trace all three chains at each x up to lower
width ten. They compare all restricted walks through width twelve
and packed periods, terminal counts and far centres through width
thirty-six with the uncontracted recursion.
