# Extending the stopped tree by one particle

Write S_m for the size of the [stopped root basin](peak-gap-stopped.md),
and E_m for the number of erodible rows of width m. On a basin row x
write b(x) for its zero-based last site and B(x) for the maximum of
that site throughout its ordinary cycle. The permanently empty sites
are exactly the sites above B(x). In particular E_m counts the rows
with B=m-1.

## Fibre theorem

Given x in the basin of width m, append a particle at site q with
b(x) <= q <= m, extending the row to width m+1. The result is in the
basin exactly for

    b(x) <= q <= B(x)+1.                                     (1)

No other lower rows can occur by closure under projection.

For q=b or b+1 there are no new internal holes. A permanently empty
site below b would isolate the prefix through that site from all later
cells, and would therefore be permanently empty in x too. For q>=b+2
the new particle stays put with the lower m evolving freely until b
first reaches q-1. On that step the new particle is pulled onto the
pile at q-1, giving a basin row by the first case. If this never
happens then q-1 is a permanent hole. The lower b changes by at most
one, proving (1).

Consequently

    S_(m+1) = 2 S_m + sum_(basin x) (B(x)-b(x)).              (2)

The basin sizes and the erodible counts up to width 13 are

    S   1 2 5 14 39 116 345 1052 3265 10264 32984 107287 352611
    E   1 2 5 11 29  71 193  558 1574  5017 15087  46082 149018

## Tree structure

Let U(x) insert a particle at b, and L(x) insert one at b+1.
Each tied row U(x) has two stopped children, counting the loop at the
packed root. Each L(x) has none. Every row of larger final gap has
one. Indeed the stopped sweep P is the ordinary permutation A followed
by folding every L(x) to U(x), with all other rows fixed. Both
preimages of U(x) under the fold belong to the basin by (1).

The tied rows induce the old tree since P U = U P. For each x the
new leaf L(x) runs to the tied row

    U(A^ell x),     ell = min { t>0 : b(A^t x) >= b(x) }.

This distance is one if b stays or increases. Otherwise the leaf
starts a chain of ell-1 unary vertices. Its top particle stays put
until the lower b returns to its former site, and that step ties the
particles. All unary vertices occur exactly once in these chains by
their indegree and eventual convergence to the packed root.

There is also a reverse stopped sweep Q, applying the inverse gates
only within the initial occupied span. For the contact reflection K,

    Q = K P K,     P Q P = P,     Q P Q = Q.

Indeed let pi drop the final particle at width m+1. The
[shared-rank reflection](peak-gap-reflect.md) C_m = A K_(m+1)
projects to K_m, and C_m U = L K_m because the shared suffix is
a pile of two. Thus

    K_m P = K_m pi A U = pi C_m A U = pi I L K_m = Q K_m.

Here I is the inverse ordinary sweep. On L(x) the inverse first puts
the extra particle at b. In the remaining inverse gates it stays as
an extra at that site since the pile was already positive. Finally
P Q sends L(x) to U(x) and fixes all other rows. To see this, the
inverse and forward gates through the initial last site cancel. The
last site drops under Q exactly when its input is a singleton with a
positive left neighbor. In that case the forward sweep omits the
gate restoring the singleton, giving the fold. This proves P Q P=P
and reflection gives the other identity.

## An elementary exponential lower bound

For m>=2 one has

    S_(m+1) >= 2 S_m + S_(m-1) + 2 sum_(j=1..m-2) S_j.

In (2) the excess is exactly the total number of unary vertices,
the sum of ell-1 over all phases starting a decrease of b. If the
phase starts k successive decreases before the next stay or increase,
ell>=2k. The number of phases starting **at least** k decreases is
S_(m-k), for 1<=k<m. Indeed, at the end of those k steps the last
pile has size at least k+1. Conversely such a pile undoes a decrease
in the inverse sweep by moving all but one particle to the right,
and repeats k times. Those terminal piles are precisely the images
under U^k by (1). Summing 2k-1 by successive differences gives
the bound. The recurrence with equality has generating function
(z-z²)/(1-3z+z²-z³) at initial values 1,2. Thus S_m is at least
of order r^m for r the real root of r³-3r²+r-1=0, about 2.769.

## Implementation

[peak_gap_tree.py](peak_gap_tree.py) assigns each lower row a
contiguous interval of indices by (1). Both successors are direct
index calculations. On a tied row use U(P x) for P, and for A
separate the new particle by one site if the lower site does not
decrease. Otherwise, when q>b, the lower row becomes A x. With
r=b(A x), keep the new site at q if q>=r+2, and put it at r in
the other cases, except for an ordinary step with q=r which sends
it on to r+1. These are the [one-rank rules](peak-gap-release.md).
A cycle scan then labels B in the new table.

The total work is O(S_n) word operations since S at least doubles
on each extension. Space is O(S_n) words of O(n) bits. This gives
a cold exact count of the packed period and terminal visits from the
final table, with exponential cost. Run
`python -m unittest peak_gap_tree_test` for direct checks against
the two sweeps, the closure and the packed periods.
