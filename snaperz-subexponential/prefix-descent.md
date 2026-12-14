# How many labels survive a projected cut?

At 64 visible cells with 94 hidden cells the
[projected component](prefix-thresholds.md) contains at least

    4,647,985,909,007,237,458,743,106,679,064,711,300

different section labels at the largest mass. Even counting only
distinct prefixes of the [last-digit intervals](prefix-stacks.md)
gives more than \(10^{35}\). This is a lower bound for a graph in
which the hidden cells can be replaced at every step. How many
labels the [physical lift](prefix-lift.md) visits remains open.

## Results

Use h for the wall site, \(m=h+1\) for the visible width, d for
the hidden width and \(N=m+d\). Let \(K_h(N)\) be the labels in
the projected component of the packed root. Write \(k=h-16\)
and let \(P(u,v)\) count nonnegative walks from zero with u steps
of +1 and v steps of −2, in any order.

**Finite range.** At every \(17\le h\le63\) and every \(d\ge2k\),

\[
            |K_h(h+1+d)|\ \ge\ P(d+2,k).
\]

In particular at \(d=2k\) this gives
\[
           \frac{1}{2k+3}\binom{3k+3}{k+1}.
\]
It suffices to check a [short word](results/prefix-descent.txt)
per h. The words use at most seven units of surplus at any one
wall in the check.

**Fixed cut.** For any fixed \(h>16\), as d goes to infinity,

\[
       |K_h(h+1+d)| = c_h\,\frac{d^k}{k!} + O_h(d^{k-1}),
       \qquad c_h\in\{0,1\}.
\]

The coefficient is one exactly when some reachable label, at
some mass, has **every digit after the first fifteen positive**.
The finite range above has \(c_h=1\) throughout. The number of
visible rows at the largest mass in the same graph is then
\(d^{k+1}/(k+1)!+O_h(d^k)\).

**Growing cut.** If the same kind of descent to wall 16 exists at
infinitely many heights h using only \(O(h)\) mass, the relaxed
label count is exponential along a sequence with \(N=O(h)\).
The proof also works for descent through a linear number of
levels ending at any minimum-mass address of positive initial
duration. Neither hypothesis has been established for an infinite
sequence. A further question is what survives at \(d=o(h)\).

## A path that can be lifted

Use the [wall matchings](wall-stacks.md). An address i has birth
mass \(B_i\), initial duration \(g_i\) and \(T_r(i)=r-B_i+g_i\).
Write \(G_h(M)\) for the graph with Q and all available \(W_r\)
edges at \(r\le M\). By [the projection rule](prefix-stacks.md#the-matching-graph)
the desired component at \(M=N\) starts at the all-zero name.
Write \(G_h^+(M)\) for the graph keeping all Q edges and requiring
\(T_r>0\) at **both** endpoints of a \(W_r\) edge.

Suppose a path in \(G_h^+(M)\) connects i to j. If \(L\ge M+3\),
**any two positive last-digit extensions** of i and j present
at L are connected in \(G_{h+1}^+(L)\).

To see this, fix a vertex x on the path. In the two stacks
above x and \(Qx\), all positive digits through \(T_L(x)-1\)
are connected. Use the reflections at \(r=L-1,L\) in order
to increment a positive digit. The reflection at L alone changes
the stack. At both masses the endpoints pass the extra test.
For a low digit the extended T equals \(r-B_x-1\ge1\). For a
high digit the extended g is at least one by the birth rule.
This already lifts all Q steps. For \(W_r x=y\) use the
upper Q edge

\[
           (Qx,T_r(x))\longleftrightarrow (Qy,T_r(y)).
\]

Both digits are positive by hypothesis. The edge exists from
mass \(r+1\) on. This proves the lift, including the case of
a path of length zero.

## Reading the certificates

Start at the all-zero name at h. Read each letter from left to right.

* Q uses the positive reflection.
* A digit s takes \(W_{B_x+s}\) at the current address x.
* D removes a **positive** final digit and lowers the wall by one.

Use \(G_h\) at the starting wall and \(G_j^+\) at every lower
wall j. Finish at wall b at a name y with \(B_y=b+1,\ g_y>0\).
In the file \(b=16\) and y is the all-zero name there. For
example, at \(h=18\) the word is Q01QDD. Suppressing the first
fifteen zeros, its addresses start at \((0,0)\), go to \((432,0)\),
then \((5,0)\), \((433,0)\), \((435,31)\), and finally \((435)\)
and the empty suffix.

Put \(k=h-b\). At wall \(j=b+i\), allocate mass
\(M_j=N-3(k-i)\), giving surplus \(d-2(k-i)\). Require
\(d\ge2k\) and check that all vertices and edges of the certificate
at this wall fit in \(M_j\). [The checker](prefix_descent.py)
computes the least d meeting these conditions. It is \(2k\)
for every supplied word.

Now reverse the descent. At each discarded digit insert an
arbitrary positive digit on the target side, within the allocated
mass at this level. The lift connects the old discarded digit
to this chosen extension. Concatenate with the recorded path
at this level. Induction gives an actual connection at the top
to **every** name extending y by k positive digits whose prefixes
fit their allocations. The recorded paths below the top require
the extra endpoint test precisely because we lift them again.

## Counting extensions

At a prefix x choose
\(u=g_x+a_i,\ a_i\ge0\). The new g is positive and the birth
mass increases by \(1+a_i\). All selected digits are positive
since the initial g is positive. Write \(S_i=a_1+\cdots+a_i\).
The conditions are exactly
\[
               S_i\le d-2(k-i),\qquad 1\le i\le k .
\]

Start a walk with two up steps, then \(d-S_k\) more up steps.
Take one down step and \(a_k\) up steps, then a down step and
\(a_{k-1}\) up steps, and so on through \(a_1\). The inequalities
are precisely nonnegativity immediately after each down step.
Every nonnegative walk of these counts starts with two up steps,
so the construction is invertible. This proves the bound.

At \(d=2k\) the walk ends at two. Append one down step to get
a nonnegative excursion with \(k+1\) down steps. Its count is
the ternary Catalan number above. Indeed a nonempty excursion
has a unique form \(X\,{+}1\,Y\,{+}1\,Z\,{-}2\), with X,Y,Z
excursions, by taking the last upward departures from levels
zero and one. The generating function satisfies \(F=1+zF^3\)
and the formula follows by coefficient extraction. Dropping
the final digit of the address gives at least \(P(d,k-1)\)
different shorter names, since every such prefix has a valid
extension with \(a_k=0\). This gives the interval count in the
opening example.

## Why the leading coefficient is determined by one reachable label

Starting at height 16 the first fifteen digits stay zero. At that
wall the [single kernel](wall-kernels.md) is fixed by both
matchings at every mass. The stack formulas preserve the initial
digits under Q and W, including the induced returns at zero.

For a fixed height all g and outside durations D are bounded by
a constant depending only on the height, uniformly in the mass.
Indeed after a clearing step at the wall there is a gap of
\(D-1\) consecutive zeros. From the last such phase run the
inverse sweep. The first positive wall value occurs after
\(D-1\) ticks. If some pile exceeds its distance to the wall,
the [inverse activation bound](frontier-birth.md#3-a-bound-by-the-number-of-cells-alone)
is triangular in h. Otherwise the total mass in that phase is
at most \(h(h+1)/2\), giving only finitely many rows. This bounds
D. The birth rule gives either zero or a narrower D minus one for g.

Every digit u increases the birth surplus by
\(\max(0,u-g_x)\). Thus the k free digits have sum at most
\(d+O_h(1)\). Stars and bars gives \(d^k/k!+O_h(d^{k-1})\)
as an upper bound. Requiring a zero anywhere in these k digits
gives only \(O_h(d^{k-1})\).

If an all-positive suffix is reached at some mass, record the
path at the top and k consecutive D steps. This is a valid
certificate. For all sufficiently large d the path fits. Already
the tuples with \(S_k\le d-2k\) give the full leading coefficient.
For visible rows at mass N the weight of each address is
\(T_N+D_N=N-B+O_h(1)\). For the \(N-B\) part sum the counts
of names with birth mass at most r over \(h+1\le r<N\).
The upper stars and bars bound and the lower extension bound
at each r give the row estimate by nesting of the components.

Run `python3 prefix_descent.py` for all the certified bounds.
The [tests](test_prefix_descent.py) compare the actual constructed
subsets with independent component searches at small cuts and
check the walk enumeration, including all 47 certified thresholds.
