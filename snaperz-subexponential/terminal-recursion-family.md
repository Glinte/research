# The arithmetic family is a weighted one-leaf seed

Take the [arithmetic family](arithmetic_return_family.py) with
arbitrary integers \(d,q\ge0\). For mass and dimension \(m\)
its transition exchanges a positive head \(a\) for \(a\)
injections, sweeps the entire row \(q\) times and its tail \(d\)
times. The clock is \(a+q+d\).

**Seed theorem.** Start the [one-particle tree](terminal-recursion-growth.md)
at dimension one with a single leaf, \(s=1,g=q,f(0)=0\).
At every dimension give the last \(U\) of the lexically last
leaf weight \(d\) instead of one. Use full elapsed times for
all temporal matches, so the first backward-excursion duration
is \(d+1\). Grow by exactly the same rule as the ordinary tree.
The cycle of the last leaf at dimension \(m\) gives the full
weighted packed family period and the number of last-site visits
on the suspension below. In particular at the certified
[kernels](unimodal-return-kernels.md) these give the physical
period and terminal visits.

The [sparse version](terminal_recursion_family.py) only changes
the initial stay and the cost of the descent through the root.
For the sixteen-site reduction use \((d,q)=(31,435)\). For
example

    from terminal_recursion_family import count
    print(count(28))  # (7520, 78)

The reduced tree has dimension twelve here. The method applies
the same construction to every later dimension, without a new
kernel test. This gives another recurrence for an entire
parameterized family. A subexponential bound on the number of
sparse requests is still missing.

## Reservoir dynamics

Number the physical sites \(1,\ldots,m\), with a reservoir at
site zero. Total mass, including the reservoir, is \(m\). Use
these stages cyclically.

1. With the reservoir empty, pull the entire positive head into it
   and sweep just the remaining tail \(d\) times.
2. While the reservoir has mass, release one unit to the head and
   sweep the whole physical row.
3. Sweep the row freely \(q\) times.

Use one tick per sweep, doing the pull at the start of the first
tail tick. If \(d=0\), do it at the start of the first release
tick. The register keeps the stage and the number of remaining
waits or free sweeps. At the start of releases, putting the stored
mass back in the empty head for reading gives exactly the input to
the arithmetic family. Thus successive such observations realize
its step with the stated clock. The packed family root occurs at
the start of releases with all mass in the reservoir.

There is one convention at the root. When the pull clears the
entire physical row, count the pull and all \(d\) tail sweeps as
one \(U\) from site one to site zero of weight \(d\). This
can include a zero-time edge. Keep the root as a separate vertex
even in that case. No terminal visit is lost in the empty tail.
For visits throughout count positive final sites after each actual
tick.

Call the last occupied site the height, using zero at the root.
Away from that special edge every step has unit weight. At
dimension one the root releases once, the head remains a singleton
for \(q\) free sweeps and the special edge returns it. This is
the asserted initial leaf with visits \(q+1\).

## Adding a particle

We construct a closed set of reservoir states at each dimension.
It need only contain the packed root. The initial set consists
of the states just described. With \(x\) a state at the old
dimension, retain its stage and append a zero physical site. Use
two operations.

* \(Jx\) adds a unit to the last pile, including the reservoir
  pile at the root.
* \(a(x)\) puts the new unit immediately to the right of that
  pile. At the root this is the state just after the first
  release in the new dimension, with the old mass still stored.

Write \(A\) for a reservoir step at the appropriate dimension.
For a right move define \(P x\) by folding the new singleton of
\(A x\) onto its preceding pile. At height zero this fold gives
the root again. On a left move or stay put \(P x=A x\).

For a lower \(U\), one has \(A Jx=J A x\). For a lower
\(F\) or \(D\), one has \(A Jx=a(Px)\).
Indeed the extra unit travels left on a pull and otherwise allows
a unit to spill to the right. At the root the release always
makes a new singleton. The heavy root edge lifts to precisely
the same heavy edge. These are all the rules for the rows \(Jx\).

On the other rows, a lower \(D\) gives \(A a(x)=a(Ax)\)
by spilling a second unit one more site to the right. A lower
\(F\) gives \(A a(x)=J A x\) by a pull into the effective
singleton. These statements also hold on a free singleton in
dimension one and on the first release from the root.

For a lower \(U\) at site \(h\) let \(y\) be the next lower
row of height \(h\), reached in \(l\) ticks counting the
opening and closing moves. From \(a(x)\) the new singleton at
\(h+1\) stays put until that return. The returning singleton
at \(h\) pulls it in, reaching \(Jy\). Thus there are
\(l-1\) unary rows, one per intermediate tick. If the lower
excursion uses the heavy edge, the appended particle is still
present on the right, and the empty-tail contraction is expanded
back into actual tail ticks. For \(d=0\) a pull with no tail
ticks is joined directly to the release. In particular for
\(h=1\) the whole new route has \(d\) stays followed by one
left move, as the formula requires.

All these rules follow from the same boundary gate also during a
release and during a tail-only sweep. At a positive height the
phase register changes independently of a particle further right.
For a last pile at site one being pulled, the extra unit in
\(Jx\) goes into storage and the unit of \(a(x)\) stays in
the tail. Those are exactly the two special cases above.

The rows \(Jx\) are distinct, with a final pile of at least two
or the root. The rows \(a(x)\) are distinct singletons adjacent
to the preceding pile. The intervening unary rows are singletons
after a gap. They are distinct as well. Removing their last unit
recovers a lower intermediate state, with any expanded root wait
specified by its register. At a fixed height the interiors of
the corresponding excursions are disjoint. Thus this construction
gives actual states, and a return in its graph is a physical return.

## The two orders persist

The new stopped edges on the old rows satisfy \(P Jx=J Px\),
directly by folding the right steps above. At each previous
leaf \(y_i\) the new left child of \(Jy_i\) is the append at
the opening row of \(D_i\). The right child, through the
unary chain, is the append at the opening of the excursion ending
at \(D_i\). Each lower stay after that leaf adds one right child
at the corresponding old unary node. These are exactly the
\(g_i+2\) leaves of the [growth rule](terminal-recursion-growth.md#growth-to-mass-r1),
with the right chain at \(Jy_i\) contributing \(d_i-1\)
stays using the full lower duration. The ordinary successors
follow by the same append rules. In particular all rows lie on
cycles since the induced leaf successor is a permutation and
the intervening rows occur once on the associated paths.

The unique root edge is the last downward step of the rightmost
leaf. Its weight adds \(d-1\) on precisely this descent. In a
sparse backward search include this correction both in any
intervening complete list containing that edge and in the last
partial descent if it reaches the root. Only a group containing
the last child of the rightmost parent can qualify. This is the
test in [the code](terminal_recursion_family.py).

For a [whole-period translation](terminal-recursion-translation.md)
the stored prefix includes the phase register. During a genuine
stay the suffix still evolves freely. In the exceptional seed
case \(h=1\) the stays are the free sweeps themselves. The
suffix table therefore uses ordinary unweighted trees. No
translated interval can contain the root descent since its
positive prefix height is retained.

Finally an ordinary [active return](wall-cut.md) at a certified
kernel has exactly these three stages with the same positive
final-site observations. This identifies the reported visits
on the physical lap. Run `python3 -m unittest test_terminal_recursion_family`
for arbitrary small exponents, binary parameters including
\(d=2^{1000}+9,q=3^{1000}+17\), and direct packed comparisons
at every supplied kernel.
