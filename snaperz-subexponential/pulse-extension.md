# Adding one particle to the tilted columns

Write B for the [tilted column](tilted-columns.md) step, on tuples x
of m mark positions with x_0=0 and x_j<=3j, and p(x) for the final
position. One such step counts two ordinary sweeps in the native
even problem. Call the states (x,r), p(x)<r<=3m, the children of x.

**Theorem.** Exactly one child has its last mark move left. On all
the other children the projection deleting that mark follows B.
Between successive left moves the last mark first advances one
site each tick, then stays in place. The induced map on left moves
is a permutation of the smaller set of m-mark states. Each of its
steps requires at most one first-passage query on an m-mark orbit
and O(m) further smaller steps. The terminal count comes from the
duration of that query alone.

This gives an exact [period and midpoint counter](pulse_extension.py)
with an all-input rule for moving to the smaller width. Its
first-passage query may still be long, and the number of such
queries is not bounded subexponentially.

## The exceptional extension

Let L(x) be one plus the length of the marked ternary column,
including its auxiliary nonzeros, after trimming trailing zeros.
Then

    p(x)+2 <= L(x) <= 3m,        L(Bx)=p(x)+3.              (1)

The first bounds follow from the column size rule. At the last
mark p the register is initially empty, so site p+1 in the output
is either 2 or 1. No later site is occupied. This proves the
identity in (1). For m>=2 write x=(u,s), and put

    D(x) = (u, max(s,L(u))),     D((0)) = (0).

The extension formula is

    B(x,r) = (B x, r+1)             if r < L(x),
             (B D(x), p(x)+1)       if r = L(x),
             (B x, r)               if r > L(x).            (2)

To prove it, the ternary word before the added mark agrees with
the old one, by triangular recovery of the auxiliary bits. Trailing
auxiliaries after the last mark never change the register there.
The last run of positive symbols has no holes through its end.
If r<L, the predecessor of the added mark is nonzero and the mark
advances. If r>L, the two preceding sites are zero. The mark is
taken up by the register at r and emitted at r-1, leaving the old
prefix calculation untouched. In both cases restrict to the new
2s to get (2).

If r=L there is exactly one intervening zero. The register carries
the new mark left to the start k of the old last positive run.
Here k is marked 2, since a run cannot start with a 1. The output
gains the mark k+1 and all old output marks stay. If k=p(x) the
new final position is p(x)+1. Otherwise the mark at p(x) advances
to p(x)+1 too and is the last one.

To identify the preceding marks, write x=(u,s). For s>L(u), k=s
and we simply retain B x. For s=L(u), k=s again, so the claimed
formula holds there too. For s<L(u), the mark at s extends or
lies inside the final run of u. The added mark k+1 is exactly the
one gained in B(u,L(u)), while removing the advancing last mark
s+1 leaves the other output marks of u. This proves (2), including
the one-mark case directly.

## Which smaller states are needed?

In the fibre above x, all the nonspecial children together cover
exactly the extensions (B x,r) for p(x)+2<=r<=3m. Hence by
bijectivity the special outputs are exactly the missing slots.
In particular

    x -> (B D(x), p(x))

is a bijection onto all pairs (z,r) with p(z)<=r<=p(B^(-1)z).
The number of slots above z is the nonnegative integer
1+p(B^(-1)z)-p(z).

A cycle missing the special section has nondecreasing last site,
so that site r is constant. By (1) and (2) these cycles are
exactly the stationary extensions of smaller cycles C by

    r > 3 + max_(x in C) p(x).

All others meet the section. In particular with R_m=(0,...,m-1),
D(R_m)=(R_(m-1),L(R_(m-1))) when m>=2. Induction using (2)
gives B(R_m,L(R_m))=R_(m+1). So the section permutation at R_m
is always sufficient for the canonical count.

## A weighted return through one smaller height level

Take a special child (x,L(x)). Put z=B D(x), a=p(x), and set
z_j=B^j z, p_j=p(z_j). By the slot property p_0<=a. At time one,
the child is (z,a+1). There are two cases.

1. For p_0<a, set h=a-1 and find u=min{j>=0 : p_j=h}.
   There is such a j since the preceding p value was at least a
   and rises have size at most one. After the first independent
   child step the final site is a+2. Its threshold is then p_0+3.
   It remains at a+2 until the threshold p_u+3 equals it.
2. For p_0=a, let b be the first j with p_(j+1)<=p_j. There are
   at most 2m-2 initial rises. Set h=p_b and find the **next**
   u>b with p_u=h. Existence follows from periodicity and rises
   of size at most one. The final site follows p_j+1 through j=b,
   advances two further steps, then stays at h+3 until the threshold
   p_u+3 matches it.

Indeed at j=0 the threshold exceeds the final site by at least
two. Before any subsequent match, (1) gives the threshold at
index j+1 as p_j+3. This verifies both rules including immediate
equalities. In either case the next special child has parent
z_(u+1), and the elapsed time is **u+2**.

Count visits to site 3m excluding the initial column and including
the final column. In case 1 the final site never exceeds 3m-1.
In case 2 it reaches 3m exactly when h=3m-3, and then the count is
u-b. Those are precisely indices b+2 through u+1. Thus the same
smaller query supplies both the elapsed time and the midpoint
contribution with no extra history query.

Iterate from R_m to its first return, doubling the total elapsed
time to get p_(2m+2) and taking the total visits modulo two for
epsilon. Each return has elapsed time at least two. The literal
implementation uses O(m^2) setup work per return and O(m) per
subsequent column, apart from integer costs. It uses no precomputed
cycle catalogue. For instance at n=18 one special step spans all
234 columns, with 218 visits at the last site. Longer widths can
have many special steps, even when almost all first-passage queries
are short.

Run `python -m unittest test_pulse_extension`. Checks include
every section return through six parent particles, a partition
of the full child domain into returning and stationary extensions
through five parent particles, and scalar canonical counts through
width 38.
