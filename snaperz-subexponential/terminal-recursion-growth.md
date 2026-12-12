# One-particle growth at every mass by two Dyck orders

The [native binary tree](terminal-recursion-dyck.md) has an analogue
on the entire [stopped root basin](peak-gap-stopped.md) at every
mass, including odd widths. Genuine stays give one more integer per
leaf. One growth step has an induced permutation on just **two
copies of the old leaves**. Selecting its outgoing branch needs
only the parity of that integer.

## Contracting the unary edges

Let \(r\ge2\) be the mass and width, and \(h\) the last occupied
site, numbered from zero. Use \(U,D,F\) for a step of this site
left, right, or stationary respectively. The letter \(F\) here
means a genuine stay. Use ordinary sweep \(A\), inverse \(I\),
and stopped sweep \(P\). Divide the basin into

* leaves \(X\), last pile one with positive left neighbor,
* internal rows \(Y\), last pile at least two,
* unary rows \(Z\), last pile one with zero left neighbor.

These are post-\(D,U,F\) respectively by the [last-gap
rule](peak-gap-tree.md). A stay or a left move takes the stopped
step. A stay requires an initial singleton. Every unary row has
one stopped child and every internal row has two. Contract each
unary chain in the [binary code](peak-gap-code.md). Each such
chain runs forward from a leaf into an internal row. Indeed a stay
requires a singleton, and the unary chain must end by convergence.
It ends with a left move since a gap of at least two cannot directly
give a right move. This gives a full binary tree, with the zero
child of the root again itself. A right edge into a leaf can now
include an arbitrary number of zero bits after its one bit. Other
tree edges retain their single bits.

Index leaves \(y_i\) lexically from zero, using either original
codes or their contracted tree addresses. Write \(s_i\) for the
number of trailing ones of the contracted address. Write \(g_i\)
for the number of stays from this leaf before the next motion,
and \(f(i)\) for the next leaf. Its ordinary route is
\[
                  F^{g_i} U^{s_i} D.
\]
After the initial stays every left move takes a right-child edge
back to its parent, until a left-child edge or the loop at the
root gives a right move instead. No stays intervene because a
post-\(U\) pile has size at least two. In particular \(s_i=0\)
implies \(g_i=0\).

## Matchings

Ignore \(F\) for the two [Dyck scans](terminal-recursion-dyck.md#the-two-arrays-and-matchings).
In lexical order the letters \(D_i U^{s_i}\) have \(D\) opening,
and the \(U\) closing \(D_{i+1}\) is labelled \(U_i\), with
indices cyclic. The height just after \(D_i\) is the leaf height
\(h_i\). The state just after \(U_i\) is the internal node
\(z_i\) between leaves \(i,i+1\), taking the root at wrap.
Indeed \(U_i\) closes the right child edge at that node. If the
edge has unary rows, the final left move has the same endpoint.

In time order, following \(f\), let \(m(i)\) be the closing
\(D\) label for the opening \(U_i\). Now use **full elapsed
durations** \(d_j\) of the excursion ending at \(D_j\), from
its matched \(U\) through that \(D\) inclusive. Count all
intervening stays. This is the time to reach height \(h_j\)
again backwards from \(y_j\). Write \(\sigma\) for the next
letter in time order ignoring stays.

## Growth to mass r+1

Replace each old index \(i\) in lexical order by a list
\((i,k)\), \(0\le k\le g_i+1\). Its new data in that order are
\[
\begin{aligned}
    s^+ &= (0,1^{g_i},s_i+1),\\
    g^+ &= (0,d_i-1,0^{g_i}),\\
    h^+_{i,k} &= h_i+[k>0].
\end{aligned}
\]
Here an exponent denotes a repeated entry. For the new time
successor put
\[
      e(D_j)=(j,0),\qquad e(U_j)=(m(j),1).
\]
Then
\[
 f^+(i,k)=
 \begin{cases}
 (i,k+2) & k<g_i,\\
 e(\sigma(D_i)) & k=g_i,\\
 e(\sigma(U_i)) & k=g_i+1.
 \end{cases}
\]

To prove the lists, every old row \(x\) persists as \(\iota(x)\)
by adding one unit at its last site. These are precisely the new
internal nodes. Leaf \((i,0)\) is the zero child of
\(\iota(y_i)\), and leaf \((i,1)\) its contracted one child.
The first bit of the latter edge gives the earlier prefix
\(I y_i\) through site \(h_i\). Subsequent zero bits act
as inverse sweeps with no charge while that site is zero. Its
first positive value occurs at backward time \(d_i\), giving
\(d_i-1\) unary steps. Each of the old unary rows
\(A^b y_i\), \(1\le b\le g_i\), gives a further new leaf
\((i,b+1)\) by a single one edge. Indeed its inverse keeps
the terminal singleton. In lexical order these leaves follow the
first two and appear in increasing \(b\). Their addresses climb
one right edge, and the last of the list also inherits all
\(s_i\) old right edges. This proves the array formulas.

For the successor proof there is a useful bijection. Every old
step starting at row \(x\) corresponds to the new leaf
\(a(x)\) obtained by putting a singleton immediately to the
right of its last pile. Removing the singleton recovers the old
basin row by projection. Conversely every such append is in the
basin by the [fibre theorem](peak-gap-tree.md).

* A \(D_i\) step gives \(a(x)=(i,0)\) since
  \(P a(x)=\iota(y_i)\) by a suppressed right move.
* A \(U_j\) step gives \(a(x)=(m(j),1)\) by the backward
  excursion description of that new leaf.
* Stay \(b\) after leaf \(i\), starting at \(A^{b-1}y_i\),
  gives \(a(x)=(i,b+1)\). Its next sweep takes the new
  singleton left, reaching \(\iota(A^b y_i)\).

From \((i,0)\) one ordinary step gives \(a(y_i)\).
From \((i,1)\) the unary chain and its final left move give
\(\iota(y_i)\). From each \((i,b+1)\) one left move gives
\(\iota(A^b y_i)\). When an old stay is next at \(x\),
\(A\iota(x)=a(Ax)\), since the extra unit turns a singleton
into a pile of two. This yields the jumps by two and the exit
after the last stay, with destination \(e(\sigma(D_i))\).
Finally at the last child in the list, once at
\(\iota(A^{g_i}y_i)\), trim the \(s_i\) ones by left moves.
The next ordinary step spills one unit and gives \(a(z_i)\),
hence \(e(\sigma(U_i))\). No stay is possible immediately
after that lower \(U_i\).

## Counting on two copies

Induce \(f^+\) on heads \((i,b)\) with \(b=0,1\).
Put \(t=(g_i+b)\bmod 2\). The run from this head ends at
index \(k=g_i+t\), so its exit uses \(D_i\) for \(t=0\)
or \(U_i\) for \(t=1\) in the formula above. The exact
duration and number of terminal visits up to the next head are
\[
   g_i+1+t(1+s_i)+b(d_i-1),\qquad
   [h_i=r-1]\big((g_i+t-b)/2+b d_i\big).
\]
Indeed the run has \((g_i+t-b)/2+1\) leaves, each charged one
plus its new \(s\) and \(g\). Only leaves of height \(r\)
can give terminal visits, each contributing one plus its new
\(g\). The last child of the last leaf \(i\) is reached by taking
only right edges in the contracted tree. Every such edge is one
inverse sweep followed by any inverse stays along that unary
chain. Thus this child lies on the packed cycle, even when its
original code ends with zero bits. Start on its head
\(b=(g_i+1)\bmod2\) and sum to closure.

For example, start at mass two with \(s=(1),g=(0),f=(0)\).
The [implementation](terminal_recursion_growth.py) grows these arrays
and counts by the induced permutation for the last extension.
There are exactly as many leaves at mass \(r+1\) as basin rows
at mass \(r\), by the singleton bijection. Growth takes linear
word work in the new array size. Consequently the full-table
counter at width \(n\ge3\) takes \(O(S_{n-2})\) operations on
\(O(n)\)-bit numbers, where \(S_j\) is the basin size. This
is exponential. Run
`python3 -m unittest test_terminal_recursion_growth` for direct
all-leaf and head checks through mass ten and packed checks
through mass fourteen.
