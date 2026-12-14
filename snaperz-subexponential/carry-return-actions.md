# Separate binary histories by action and pile size

Use the inverse packed trajectory of width \(n\) at the nonroot
times \(1,\ldots,p-1\). At site \(i\), starting at zero, let
\(L,S,U\) be left, own and right support, with empty exteriors.
All words below use this same time axis, but each word can take
unrelated copies from its own past.

Define three actions at positive sites. \(G\) gains one,
\(H\) holds, and \(D\) discharges.

| Mask | Condition |
|---|---|
| \(G\) | 011 |
| \(H\) | 111 |
| \(D\) | \(SU=10\) |
| \(E\) | 010 |
| \(F\) | 110 |
| \(Z\) | \(SU=00\) |

Keep \(E,F,Z\) as three separate binary histories per site.
For each action \(G,H,D\) choose a partition tree of possible
positive sizes \(1,\ldots,n-i\). Its root contains all those
sizes and the leaves are singletons. Each internal node partitions
its set into at least two children. Use a constant upper bound on
the number of children. Keep **one binary history per node**. Its
bit says that the action occurs with size in that set, and is
zero on all other ticks. A separate tree per site and action is
allowed. Use trees constructible in polynomial time from \(n\).

Let \(B\) be the maximum of one and all the substring ratios
(number of different length-\(k\) factors divided by \(k\))
of these individual binary words. The [counter](carry_return_actions.py)
computes the period, terminal parity and pulse count from \(n\)
in deterministic \(\operatorname{poly}(n,B)\) bit work. The
default trees split consecutive sizes into up to four equal or
nearly equal parts. There is no growth bound on \(B\) yet.

## Linear tests

Write \(G_i,H_i,D_i\) for root bits and use a second subscript
\(b\) for singleton leaves. Test the sum of children against
their parent at every internal node. Write
\(S_i=G_i+H_i+D_i\) as an expression. At each tick require

\[
\begin{aligned}
 D_i &= E_i+F_i,\\
 H_i+F_i &= G_{i-1}+H_{i-1},\\
 1 &= Z_i+D_i+S_{i+1}.
\end{aligned}
\]

Missing sites have zero fields. Also require \(G_{n-1}+H_{n-1}=0\).
At each transition within the proposal require, for every
\(1\le b\le n-i\),

\[
 G'_{i,b}+H'_{i,b}+D'_{i,b}
 = H_{i,b} + D_{i-1,b+1}
    +\begin{cases}
       E_i & b=1,\\
       G_{i,b-1} & b>1 .
     \end{cases}
\]

Every genuine interval passes. In particular a discharge sends
its size minus one into the empty site to its right. At the
discharging site itself a singleton remains exactly in case \(E\).
All tests have at most six terms except possibly a tree sum.

Conversely start with a literal comparison of the first row's bits.
Induct from a verified row. At each site the right sides of the
transition equations over all \(b\) are precisely the indicators
of the next actual positive size. This follows from the
[inverse sweep](local-history.md) and the site bound \(x_i\le n-i\)
from the Catalan prefix inequalities. Nonnegativity forces exactly
one leaf at each positive site and none at an empty site. The tree
tests give all internal masks, so \(S_i\) is the true support.

It remains to identify the action. The edge equation implies
\(G_i+H_i\le S_{i+1}\), since \(H_{i+1}+F_{i+1}\le S_{i+1}\).
The same inequality holds at the right boundary. Also
\(D_i\le 1-S_{i+1}\) by the \(Z\) equation. Hence
\(G_i+H_i=S_i S_{i+1}\), and \(D_i,Z_i\) are forced.
Now \(H_i+F_i=S_{i-1}S_i\) determines the left bit at every
positive site. This fixes all actions and the \(E,F\) split.
The proof handles a final predicted row with no outgoing tick.

## Discovery

The [sum test](carry-return-linear.md) finds the first discrepancy
of any one equation in polynomial bit work. Apply it to the
separate proposed intervals, cutting off one endpoint as needed
for transitions. Count a failed transition at its second row.
Take the earliest failure of any test, including the first-row
comparison. By induction the entire preceding block is correct.
Every failure includes a false prediction by that row since true
blocks pass all the checks. No proposed joint word is needed.

Run the [ordinary predictor](local-history.md) on each separate
mask, taking the shortest offered duration and doing a literal
sweep when needed. A successful copy cannot include the root,
since its head would discharge size \(n\), which never occurred
in the stored intervals. Read the endpoint using the singleton
leaves. The terminal \(D\) mask gives terminal parity. The
width-one nonroot lap is empty.

There are \(O(n^2)\) masks. The predictor bound gives
\(O(B\log^2(p+1))\) phrases per mask and polynomially many
rounds, so this also proves the discovery cost. Equivalently a
uniform subexponential grammar bound for the individual masks
would suffice for subexponential counting. The
[individual occupancy criterion](local-history.md) implies this
one. Its bounded-ambiguity lift gives \((x_i,U)\), and at
positive sites \(L=1+x_i U-x'_i\). One adjacent-letter scan
provides every mask separately, with the known final root for
the last transition. The converse is open.

    from carry_return_actions import packed
    print(packed(13))

    python3 -m unittest test_carry_return_actions

The [tests](test_carry_return_actions.py) include a tree grouping
even and odd sizes, independent source offsets, a last-bit change
after more than \(2^{34}\) ticks and literal packed counts.
