# Sparse matching at all masses

Use the [one-particle arrays](terminal-recursion-growth.md). A
label is a tuple of child numbers, starting at empty for mass two.
A head \((i,b)\) with \(b=0,1\) denotes the group of child
numbers \(b,b+2,\ldots,g_i+t\), with \(t=(g_i+b)\bmod 2\).
The following rules compute individual matchings and their durations
by searching only the lower head permutation. They apply at both
parities of the physical width.

## Slots and head peaks

In the lexical Dyck scan every child \((i,k)\) with \(k>0\)
closes its own open immediately after it. Thus the first \(U\)
slot there has label \((i,k-1)\). The final child
\((i,g_i+1)\) then inherits every slot of the old leaf \(i\),
replacing an old label \(j\) by \((j,g_j+1)\). These rules
give both directions of the location map. The ordinary leaf
successor and inverse follow from the growth rule by smaller
matching queries. The same holds for the head permutation and
its inverse, since its exit at \(i\) just exchanges branches
according to \(g_i\bmod2\).

The peak of head \((i,b)\) is the highest site on its list of
children. Its valley is the height after the list, just before
the right move to the next head. They are
\[
    p(i,b)=h_i+[b=1\text{ or }g_i>0],\qquad
    v(i,b)=h_i-t s_i .
\]
These formulas use the new heights and the final child's run
length. During the list only index zero has height \(h_i\).
Every other index is at \(h_i+1\). Among those, each one
strictly before the final child has one \(U\) followed immediately
by a \(D\), matching in duration two. Any stays there occur
before the \(U\).

## Match in either direction

An opening at slot \(a\) of the final child \((i,g_i+1)\) has
height \(H=h_i+2-a\). Follow the head permutation from the
corresponding head to the first later list with peak at least
\(H\). If this list is \((j,b)\), its first \(D\) reaching
\(H\) arrives at child \(b\) when \(h_j+b=H\) and child
two otherwise. These rules and the immediate matches above
account for every opening.

For a closing \(D\) at child \(k\ge3\) use the immediate
opening with label \((i,k-3)\). For \(k=0,1,2\), start at
height \(H=h_i+[k>0]\). Its initial ascent into the list
takes \(1+[k=2]\) steps. Go backwards from the preceding head
to the first list of peak at least \(H\), charging the full
duration of each intervening list. In the first sufficient list
\((j,b)\) the opening lies on its final descent, in slot
\(h_j+2-H\) of child \(g_j+t\) with \(t=(g_j+b)\bmod2\).
Charge \(H-v(j,b)\) more steps. No stays intervene in this
part of the descent. Thus the sum is the exact duration, and
the opening slot gives the label by the lexical rule.

## A five-tick jump

For \(3\le k\) with \(k+5\le g_i+1\), two successive head
advances at **the next mass** send
\[
            ((i,k),b)\longmapsto ((i,k+5),b)
\]
in five sweeps. If \(h_i\) is maximal they count two terminal
visits, otherwise none. Indeed in this range the needed intermediate
children have \(s=1,g=0\) and backward-excursion duration two.
From head zero the next \(U\) after the \(D\) takes the
immediate match at child \(k+2\), head one. From head one,
the \(U\) labelled \((i,k)\) is the only slot at child
\(k+1\), so the following \(D\) is at child \(k+3\), head
zero. These advances cost one and four respectively. Both
orders work up to and including the last child as destination.
The packed starting head has the final child number in every
earlier coordinate, so this jump cannot skip its first return.
All consecutive copies can be charged by one division.

The [implementation](terminal_recursion_heads.py) memoizes only
encountered labels and slots. As for the [even sparse
recursion](terminal-recursion-sparse.md#resources), the total
bit work with full memoization is polynomial in width times the
number of distinct query keys. For a fixed height the interiors
of the searched excursions are disjoint, and each intermediate
list charges a queried head or inverse head. Each jump ends
within four of the last child, so successive jumps need an
intervening ordinary advance. This still leaves the number of
distinct keys to be bounded. Run
`python3 -m unittest test_terminal_recursion_heads` for direct
all-label checks through mass eleven and packed checks through
mass thirty.
