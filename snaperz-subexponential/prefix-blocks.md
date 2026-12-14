# A repeating 32-wall descent gives exponential projected components

Let h be the wall site, \(h+1\) the visible width, d the hidden
width and \(N=h+1+d\). Write \(K_h(N)\) for the packed component
of the [projected label graph](prefix-stacks.md). Let \(P(u,v)\)
count nonnegative walks from zero with u steps \(+1\) and v steps
\(-2\). Put \(r=(-h)\bmod 32\) in the range 0 through 31.

**Theorem.** For any multiple b of 32 with \(160\le b<h\), put
\(k=h-b\). Then
\[
        d\ge 2k+3r \quad\Longrightarrow\quad
        |K_h(h+1+d)|\ \ge\ P(d+2-3r,k).
\]
At equality this is the ternary Catalan number
\[
               \frac{1}{2k+3}\binom{3k+3}{k+1}.
\]
In particular, at every sufficiently large h, taking \(b=160\)
and the minimum stated d gives \(N=3h+O(1)\) with at least
\((27/4)^{h+o(h)}\) labels. Even the number of last-digit
intervals is exponential here, by dropping one more digit.
Taking b closer to h gives exponential growth for **any**
fixed positive ratio of hidden to visible width. For growing
sublinear d the estimate gives \(\exp(\Omega(d))\) and leaves
open whether the count can be exponential in h.

This obstructs enumeration of the whole relaxed component.
The [actual packed orbit](prefix-lift.md) can visit far fewer
labels. This lower bound says nothing about its running time.
The [alternating mass allocation](prefix-allowance.md) uses
the same certificate to improve the bound when fewer cells
are hidden.

## A block independent of the lower width

Use the [positive path rule](prefix-descent.md#a-path-that-can-be-lifted)
and its [certificate alphabet](prefix-descent.md#reading-the-certificates).
At every multiple b of 32 at least 160, the following word descends
from the packed address at \(b+32\) to wall b. Join the two lines.

~~~
Q10Q3QD3QD2Q3QDDDD2QDDQ1Q3Q2Q01Q3QDD0103030303Q01QDDQ3QD03QD
0103QD233QD13QD10QD12QDD0QD012QD1QDDQ2QDDDQDDD1QDD
~~~

Every W step has positive duration \(T\) on both sides, including
at the top wall. At height \(b+i\) all vertices and edges fit
mass \(b+1+3i\). The endpoint has birth \(b+1\) and initial
duration 15. To continue, append \((3Q)^8\) at b. This takes
mass at most \(b+4\) and returns to the packed address there.

The [finite verifier](prefix_blocks.py) uses the ordinary
[stack rules](wall-stacks.md#the-recursion) for all 32 added
digits. It subtracts b from every mass. It remains to justify
why its bottom matching calls work at every b.

### A common erasure record

Put \(E_t=G^t O_b\), erasing any new terminal one after each
sweep of the initially all-one word. The first 7892 erasure bits
are the same at every such b. The ones occur at ticks

~~~
436..443   4864..4871   4888..4895   4904..4911   7892
~~~

The verifier sweeps widths 160 and 192 and checks equality.
Appending a singleton preserves equality for the same horizon
by [queue composition](queue-cycles.md). Appending 32 at a time
proves the assertion by induction.

Write \(d_t\) for the bit at tick t, starting at one. With any
suffix z the full sweep satisfies
\[
      A(E_{t-1}\Vert z)
            =E_t\Vert A(1^{d_t}\Vert z).
\]
Thus only the suffix needs to be stored. To reverse from
\(E_t\Vert y\), apply the inverse sweep to y. When \(d_t=1\)
the verifier requires and strips an initial one from the result.
This check makes the reverse step exact by the displayed identity
and bijectivity. All steps stay within the common time range.

### Signed names at the bottom wall

In the [wall notation](wall-stacks.md#two-reflections), \(e_i\)
is the last positive phase at address i, just before a pull.
A positive signed name \((+,t,z)\) represents i when the prefix
before its terminal pile is \(E_t\Vert z\). A negative name with
the same data represents \(Qi\). The terminal pile can have any
positive size without changing this prefix, so
\[
                    B_i-b=1+\sum z_j-|z|.
\]
The verifier checks the prefix width and the pull at terminal
size one. To obtain \(g_i\), invert until the first entry phase,
when the neighbor of the terminal pile is positive. For empty z
the prefix is still of width b, so no erasure has occurred and
its final cell is positive precisely at \(t=0\).

The initial packed name is \((-,435,())\). Indeed at minimum
mass the entries through the root start the next positive run
at \(O_b\Vert1\). Its last positive phase is \(E_{435}\Vert1\)
by the common first erasure, and the packed W edge is fixed.

The Q operation changes sign. For \(W_m\) at i, use terminal
size \(1+m-B_i\). From \(e_i\), advance to the next entry
and record that distance D. Continue to the end of this run,
say \(e_j\). The output name is negative since \(W_m i=Qj\).
In the other direction the input represents \(Qj\). Starting
at \(e_j\), reverse \(T_m(j)\) ticks to its entry and then
cross the zero gap back to \(e_i\). This gives the positive
name i with the same D.

The names need not be unique. Equal names always imply equal
addresses, which suffices for the fixed-edge shortcuts in the
stack recursion. If unequal names denote the same address the
verifier may keep walking. Each step still projects to the
ordinary matching, and the stopping test by birth mass is exact.
In particular an alias cannot skip the first eligible return.
The final name after the continuation agrees literally with
the starting packed name at the lower wall.

## Concatenation and truncation

First take \(H=h+r\) and work at this higher wall with hidden
width \(d-r\). Concatenate the blocks from H down to b. Omit
the final continuation at b. All earlier continuations have
at least 64 units of surplus available. The mass allocation at
wall j is \(N-3(H-j)\), sufficient by hypothesis. By
[lifting and counting](prefix-descent.md#counting-extensions)
the component at H contains the extensions by positive digits
\(g_x+a_i\) with \(a_i\ge0\) and
\[
        a_1+\cdots+a_i\le d-r-2(H-b-i),\qquad 1\le i\le H-b .
\]

Every reachable address at H truncates to a reachable address
one wall lower at the same N. Indeed projecting every sweep
with its witnessing completion gives a path at the shorter cut.
Just after the wider pull at address \((x,u)\), the shorter
wall is in the positive run of x by the
[stack identification](wall-stacks.md#the-recursion).
Its section label x therefore belongs to the lower component.
Iterate r times. Every allowed tuple of the first k increments
extends by taking the final r increments zero. Counting the first
k choices gives exactly \(P(d+2-3r,k)\), proving the claim.

Run `python3 prefix_blocks.py` to verify the block and
`python3 -m unittest test_prefix_blocks` for an independent
comparison of all bottom matching calls with full-width sweeps
at \(b=160\), including the intermediate terminal bits.
