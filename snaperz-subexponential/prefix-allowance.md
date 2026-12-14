# One extra unit of surplus for every two wall lifts

At 193 visible cells with 18 hidden cells the
[projected component](prefix-thresholds.md) contains at least
**1,022,251,765,367** labels. The same lower bound holds with
18 hidden cells at every visible width \(193+32j\), \(j\ge0\).
The proof uses the [same 32-level certificate](prefix-blocks.md).
It improves the [positive extension rule](prefix-descent.md)
by alternating mass increments of two and one. The earlier rule
used an increment of three at every level.

## Bound

Keep wall h, visible width \(h+1\), hidden width d and
\(N=h+1+d\). Put \(r=(-h)\bmod 32\) in the range 0 through
31, \(H=h+r\). Take any multiple b of 32 with \(160\le b<h\).
Set
\[
            k=h-b,\qquad l=d-r-(H-b)/2 .
\]
When \(l\ge2\), the component \(K_h(N)\) contains at least as
many labels as there are nonnegative integer tuples satisfying
\[
           a_1+\cdots+a_i\le l-1+\lfloor i/2\rfloor,
           \qquad 1\le i\le k .                                 \tag{1}
\]
The [program](prefix_allowance.py) evaluates (1) by partial
sums and uses the longest available descent.

For example, take \(r=0,\ k=2q,\ d=q+2\). The subset with
\(S_i=\sum_{j\le i}a_j\le\lfloor i/2\rfloor,\ S_k=q\)
counts nonnegative excursions with \(2q\) up steps of +1 and
q down steps of −2. Read \(a_i\) as the number of down steps
immediately after the ith up step. This gives
\[
             |K_h(N)|\ \ge\ \frac{1}{2q+1}\binom{3q}q
                         =(27/4)^{q+o(q)}.
\]
At fixed b this has exponential base \(\sqrt{27/4}\) per visible
cell. At sublinear but unbounded d, one may take \(q=d-O(1)\)
and discard at most 31 levels. In detail take
\(q=16\lfloor(d-r-2)/16\rfloor\) and \(b=H-2q\).
Use the excursions through the largest even number of digits at
most k and append a final zero increment if needed.
This proves \((27/4)^{d+o(d)}\) growth as a lower bound.
It leaves open exponential growth in h with bounded d. This
estimate concerns the relaxed projection, where every time step
may use its own hidden suffix.

## Two restrictions at the largest masses

Use [wall addresses](wall-stacks.md) with at least one digit,
and mass bound R. A positive ending means the **last digit**
is positive. Use Q and all \(W_s\) with \(s\le R\) and
\(T_s>0\) at both endpoints. In both graphs below require
positive endings at both ends of a \(W_R\) edge. Keep only
vertices admitted by the indicated column, with edges between
them. Here \(e=R-B_x\) at x.

| e | Graph A | Graph B |
|---:|---|---|
| 0 | absent | \(g_x=1\) and both x and \(Qx\) have positive endings |
| 1 | \(g_x=1\) | x has a positive ending |
| at least 2 | all | all |

**Lift.** Given a path connecting two addresses, choose a
positive last-digit extension of **each endpoint** with extended
birth mass at most R. The extensions are connected one wall
higher under either rule

* A at R lifts to B at \(R+1\).
* B at R lifts to A at \(R+2\).

The extension bound uses R in both cases. In particular there
is no requirement to choose positive extensions of every
intermediate x within that bound.

### Connections inside a pair of stacks

At x put \(g=g_x,\ U=g+e=T_R(x)\). Write \(x_u=(x,u)\)
and \(y_u=(Qx,u)\). Recall four stack facts.

1. \(W_{R+j}\) on positive digits pairs \(x_u\) with
   \(y_{U+j-u}\) whenever both digits are positive and
   the parent is present strictly below the edge mass.
2. At mass s a low child, of digit less than g, has
   \(T_s=s-B_x-1\). Every high child has positive initial
   duration, so it passes the T test at every available mass.
3. For \(B_x<R\), the children of positive digit and birth at
   most R have digits 1 through \(U-1\). The endpoint \(x_U\)
   for \(U>0\) has birth \(R+1\). Its initial duration is
   \(D_R(Qx)-1\), equal to one if \(Qx\) has a positive ending.
4. An edge \(W_s x=z\) lifts by a single Q between
   \(y_{T_s(x)}\) and \((Qz,T_s(z))\). Both digits are positive.
   When \(s=R\) these two children have initial duration one
   by the positive endings on the lower edge. Their Q mates
   have positive endings as well.

Suppose first \(e\ge2\), or \(e=1,g=1\). In either case
\(U\ge2\). On digits 1 through \(U-1\) the reflections with
sums U and \(U+1\) connect both stacks. The first pairs the
two stacks, and using both in order increments a digit until
the top. Both pass the T test by fact 2, since at \(e=1,g=1\)
all used digits are high. This connects the chosen extensions
and both sides of any lower Q step. It also reaches the child
needed in fact 4 at every \(s<R\). At \(s=R\) attach \(y_U\)
to \(x_1\) by the reflection with sum \(U+1\), and likewise
in the other stack when needed. These are the only children
used of birth \(R+1\), and fact 4 admits them even in B at
\(R+1\). All used vertices have positive endings. This proves
the entire first rule and these cases of the second.

### The three remaining cases of B to A

At upper mass \(R+2\) it suffices to keep the child births at
most \(R+1\), with initial duration one at equality. First
erase loops in the given path so no interior vertex goes back
over the same edge.

* At \(e=0\) we have \(g=U=1\). The only required digit is
  one. Both parents have positive endings, so both children
  have initial duration one. Use \(W_{R+1}\) to connect them.
* At \(e=1,g=0\), again \(U=1\). No positive child of birth
  at most R exists, so x is internal. Its only possible W
  edge is \(W_R\). Thus the path uses Q at x and \(Qx\) is
  also admitted in B, giving a positive ending on each side.
  The same two children and edge work.
* At \(e=1,g\ge2\), use the reflections with sums \(U+1,U+2\)
  on digits 1 through U. They pass the T test and give the path
  \[
               x_1,\ y_U,\ x_2,\ y_{U-1},\ldots,x_U,\ y_1 .
  \]
  The vertex \(y_U\) has initial duration one since x has a
  positive ending. If \(Qx\) also has a positive ending the
  whole path works. Otherwise \(Qx\) is absent below and we
  drop the final two vertices \(x_U,y_1\). The remaining
  path still contains all \(x_1,\ldots,x_{U-1}\), and both
  possible attachments \(y_g,y_{g+1}\) for the W steps at x.
  Here \(g\ge2\) is essential.

If a stack is its own mate, reading these paths after identifying
the copies remains valid. Concatenating the internal connections
with fact 4 proves the second lift.

## Using the block

Start with graph B at b. At wall \(b+i\) use the allowance
\[
               R_i=b+1+l+i+\lceil i/2\rceil .
\]
Even i use B, odd i use A. The final allowance at H is N.
The [block verifier](prefix_blocks.py) checks that the
recorded portion at each level uses birth masses at most
\(R_i-2\) and W masses at most \(R_i-1\), already for \(l=2\).
A continuation at the bottom of a block is used only if another
whole block follows, so there are at least 32 levels remaining
there. All recorded paths therefore pass the extra tests. A
removed positive digit has birth at most \(R_i-2\le R_{i-1}\)
before removal.

As in [the descent proof](prefix-descent.md#counting-extensions)
work back up, choosing \(u=g_x+a_i\) on the other side at each
lift. The initial g stays positive, and the birth after i lifts
is \(b+1+i+S_i\). Exactly (1) makes this at most \(R_{i-1}\).
This lifts the connections at every level. Extend the chosen
tuple by r zero increments, then [truncate](prefix-blocks.md#concatenation-and-truncation)
the r extra digits, retaining all distinctions through k.

Run `python3 -m unittest test_prefix_allowance test_prefix_blocks`
to check both the block and the graph rules. The small graph
test constructs the two graphs directly and checks **all**
allowed pairs of endpoint extensions through lower wall 6 at
each of three mass allowances.
