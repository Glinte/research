# An exact halving reduction for the sharp terminal witnesses

Let x_n be the recursive erodible witnesses in the
[sharp terminal-three theorem](terminal-three-barrier.md), and put

    P_m = (1,2,0)^floor(m/3) || 1^(m mod 3),    P_0=empty.

There are two exact endpoint identities, valid at every width:

    A_n^n(x_n) = P_n,
    G^n(x_n) = (1,2,0)^floor((n+1)/6) || 1^r,
    r = floor((n+1)/3) mod 2.                              (1)

Thus the erasure problem reduces, after exactly n steps, to a periodic
word of about half the original width. The ordinary endpoint retains
the original width. Its terminal-one visit count at times 1,...,n is

    n - floor(2n/3) + floor(n/3).                          (2)

Both endpoints and the count have compressed formulas with a constant
number of operations on O(log n)-bit integers. No orbit or erasure-time
oracle is used. Explicit output still costs its length. This is an
erasure reduction on a particular family, not a canonical period counter.

## 1. The finite projection triangle

Write pi for deletion of the rightmost unit and the final zero cell.
The finite payload calculation in the witness proof gives the stronger
identity

    pi(A_n^t x_n) = A_(n-1)^(t-1) x_(n-1),  1<=t<=n.     (3)

Here is why the calculation controls the whole state. For n not equal
to two modulo three, A_n x_n=x_(n-1)||1. During the next n-1 sweeps,
the payload is above the parent's maximal position at each fall and
is pulled down on the following rise. Stays swap the two active
positions. Every step avoids a changed arrow, as in the witness proof.
For n equal to two modulo three, start instead with
A_(n-1)^(-1)x_(n-1)||1. The parent's initial terminal history is
111011..., so the first two stays return the payload to its upper
position before the first fall. The same argument covers all n sweeps.
These are the finite windows already proved there; no infinite
three-periodic history is assumed. Width two is a direct check.

Induct on n to obtain the first identity in (1). At time n the
projection in (3) is P_(n-1). If n is one or two modulo three, the
terminal bit is one, so the full state is P_(n-1)||1. If n is zero
modulo three, that bit is zero. Since P_(n-1) ends in one, the added
rightmost unit must join that last one, giving the suffix (1,2,0).
These are exactly the three cases of P_n. The base n=1 is immediate.

## 2. Erasure follows a two-coordinate walk

At time t<=n, let d be the number of deletions so far. Then

    G^t(x_n) = A_m^s x_m,  m=n-d, s=t-d.                  (4)

Before t=n we have s<m, so the next sweep remains inside the window
of (3). A nondeleting step increases s by one. A deleting step uses
(3) to replace (m,s) by (m-1,s). The terminal theorem says the next
step deletes exactly when s+m+1 is nonzero modulo three.

The residue of s+m therefore evolves as follows:

    0 -> 2 by deletion,
    2 -> 0 without deletion,
    1 -> 0 by deletion.

Starting at s+m=n, the deletion words are consequently

    n=0 mod 3: D,N,D,N,...
    n=1 mod 3: D,D,N,D,N,...
    n=2 mod 3: N,D,N,D,... .                              (5)

Only their first n entries are asserted. At t=n, equation (4) has
s=m. Counting (5) gives

    m = 3 floor((n+1)/6) + (floor((n+1)/3) mod 2).

The ordinary endpoint identity at width m now gives the second identity
in (1), including m=0 at n=1. At most one cell is deleted per step, so
the original width-n state cannot have emptied before this checkpoint.
In particular, its exact erasure clock satisfies

    H(x_n) = n + H(G^n x_n).                             (6)

Finally, (2) counts the nonzero entries of the original terminal word
at times 1 through n. It must not be confused with the deletion count
in (5): after the first deletion those observations belong to different
systems.

## 3. The six-width affine plateaus

For q>=1 put B_q=(1,2,0)^q. Its ordinary image is R_3^q and ends in
zero. The boundary gate against an appended one is therefore idle, so

    G(B_q||1) = G(B_q),  H(B_q||1)=H(B_q).

Consequently, for every n>=5,

    H(x_n)-n = H(B_floor((n+1)/6)).                       (7)

This proves affine plateaus of six successive widths at arbitrarily
large n, without assuming a doubling law for the remaining clocks.
The exceptional small values are H(x_1)=1 and H(x_n)=n+1 for 2<=n<=4.

The [implementation](terminal_three_erasure.py) exposes compressed
endpoints, the intermediate width and phase, and the ordinary visit
count. Independent occupancy sweeps check the finite projection triangle,
every intermediate erasure phase, and both endpoints. The formulas do
not recognize an arbitrary state as x_n, nor compute its full ordinary
period. A further reduction must handle the repeated B_q blocks.
