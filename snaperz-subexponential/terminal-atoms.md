# Atoms of the terminal matching

A move of the [second matching N](terminal-turns.md) is an
**atom** if neither of the [two independent extensions](terminal-lifts.md)
can be undone to reduce its width. Orient the move by naming its
input vertex. It has a **unique** factorization

    (atom α, left Catalan word X, unused right word R).

Removing the two ends in any order gives the same α. The second
matching preserves this factorization, acting separately on the
three entries. Both vertex weights are those of α. This makes
the moves that resist decomposition precisely the full-width
atoms. The claim is specific to these extension rules.

    from terminal_atoms import factor, size
    from terminal_component import component
    atoms = {factor(v).atom for v, _ in component(28)}
    print(len(atoms), sum(size(a) == 28 for a in atoms))    # 43 10

[Implementation](terminal_atoms.py) · [Tests](test_terminal_atoms.py)

## How to find the atom

Use a vertex v with turn (z,c), lower-copy bit ℓ, code length m,
and head a or zero. Its width is n=|z|+m+2+ℓ. Write b(v) for
the period weight from the vertex table and put

    ψ(v) = m−ℓ,
    λ(v) = |z|+a+1+b(v)+ψ(Nv)−ψ(v).

This is the left extension deadline of N, the same at both ends.
The difference λ(v)−|z|−a−1 is a [positive physical time](terminal-section.md).

* On an internal read let R be the entire unused word Y. Replace
  it by h zeros, where h=|Y|−mass(Y). At an external read there
  is no right extension.
* Starting at z, run ordinary sweeps. Give site i, numbered from
  **one**, the times 1 through λ(v)−i in which to become positive.
  Take q to be the **rightmost** site that misses its deadline,
  or zero when every site succeeds. Remove X=z[:q].

The remaining vertex is α, of width n−q−mass(R), with zero right
mass at an external read by convention. Both operations together
take O(n²) coordinate work, including the computation of Nv.

## Why the last miss works

For a width-p Catalan z and any integer L>p, a nonzero balanced
cut i is a removable left prefix at deadline L if A^t(z[:i])
ends in zero for 1≤t≤L−i. At this cut the test is equivalent to
site i of the full row missing the indicated deadline. Indeed
the next gate after the internal sweep preserves positivity
of its left input, and is idle at zero.

Now take the last missed site q, **without** assuming balance.
For the first L−q sweeps the gate after q stays idle. Every
site to its right activates in that interval, because all of
their deadlines are earlier. Hence the isolated suffix has mass
at least its length. Otherwise its first prefix deficit is a
leading zero or a zero after a balanced Catalan prefix. Such a
zero is permanent. The Catalan bound requires mass at most its
length in this suffix, so equality holds. This proves that q
is balanced and gives the largest removable prefix. The argument
includes q=p.

For N we also need the converse of the left extension formula
when starting with a full vertex. Suppose X=z[:q] is balanced
and passes the L=λ(v) test. Delete it and perform the same
read, matching and reverse reconstruction. All of these give
the corresponding shorter computation. To check this directly,
write P for the terminal reached through k appends on an internal
read and k' for the corresponding count at the other end. The
budget splits as

    L−q = (k+i) + (|P|−q+s) + (k'+j),

where i,j,s are the [failure coordinates](terminal-turns.md#why-these-are-complete-coordinates).
The first k+i sweeps keep X independent through the last append.
The s successes and next failed zero fit in the remaining budget.
At reflection on P, the [balanced-cut identity](peak-gap-reflect.md)
gives the independent reflected part of X through the next
|P|−q+s units. Each of the k'+j zeros in reverse erasure then
advances that part by one inverse sweep. It ends in zero before
each of these sweeps by the terminal identity for E. A pop cannot
enter it, since the instruction stream ends in a zero and the
same terminal test holds up to that last zero. Even if the
shorter erasure reaches empty, its padded zeros are thus valid.

Externally the three budgets are m+1, the short reflection length
and m'+1, with m' the other code length. The reflection length
is the shortened turn size plus one, except going from top to
lower where it equals the shortened size. The possible terminal
test with the short word empty uses the next silence test. This
is the same accounting as in the
[direct extension](terminal-lifts.md#left). So the shorter move
is valid with deadline L−q, and its left lift recovers the full
move.

If a shorter prefix of length j<q is first removed, the next
largest removable prefix has length q−j. In fact for every
i>j the site-i deadline expires by time L−j. All these sites
have their isolated histories on the suffix after j through their
deadlines. The rightmost miss is therefore unchanged in absolute
coordinates. This also proves that the residual after removing
q is irreducible on the left.

On the right, removing all of Y except its deficit uses the
empty passing block B in the [scan test](terminal-lifts.md).
Every allowed smaller right removal preserves the failure data
and the deficit of Y. Removing its remainder leaves the same
h zeros. The left deadline is unaffected because b is unchanged
and both code lengths decrease by the same amount. Removing a
left prefix does not change Y. This proves uniqueness.

## Every occurrence of an atom

Fix an atom α and put λ=λ(α).

1. Choose any Catalan X, including empty, whose terminal site
   is absent at times 1 through λ under ordinary sweep A.
2. At an internal atom with Y=0^h, choose any parked R of
   deficit h to replace those zeros. At an external atom make
   no change on the right.

These choices generate exactly the moves with this atom, once
each. At the opposite end of the move the factors are

    (Nα, E A^λ X, ρ R),

omitting the last field for external edges. Here E is the
width-dependent terminal reflection and ρ the code reflection.
This follows from the extensions and uniqueness just proved.
The silence tests on the left reverse their order under the
reflection, and ρ preserves the parked deficit. In particular
Nα is an atom too, since any further deletion would reverse to
one at α.

Thus if C(t) is the Catalan series and L_λ(t) counts the allowed
left choices by width, the series for this directed atom by total
width is

    t^size(α) L_λ(t)                    external,
    t^size(α) L_λ(t) C(t)^(h+1)         internal.

The right factor is the [parked forest](reflection-fixed-points.md)
split at h separating zeros. Each contributes no mass. The left
factor is C(t) times the polynomial for a
[terminal zero window](terminal-boltzmann-law.md) of length λ.

For comparison F alone always reduces to the head and copy bit.
It permits deletion of z by turn validity and replacement of all
of c[1:] by its deficit in zeros at a nonempty code.

## A test directly on the read label

The left cut can be found before converting a read label to a
turn. Take

    P = terminal in the failure link,    σ=k+i       internally,
    P = external read,                   σ=m+1       externally.

Then the rightmost missed site of A^(−σ) P with the same deadline
λ(v) is exactly q.

Indeed if X was removed from z, forward reading carries it by
A^σ, so P has A^σ X as a prefix. Since λ(v)−q≥σ, the σ ordinary
sweeps from X concatenated with any Catalan continuation would
be independent. In particular A^(−σ) P begins with X, which
misses at q. Conversely, if W is the rightmost missed prefix
of A^(−σ) P, it is balanced, and the budget λ(v)−|W| is at
least σ by the three contributions to λ. So P begins with A^σ W.
Undo the read by reverse erasure, stopping at the required first
excess. It has σ zeros and ends in a zero. The terminal silence
of W at times 1 through σ keeps the inverse sweeps independent
and prevents any pop from entering W. This leaves W as a prefix
of z, eligible for the same deletion. The two maximum lengths
are therefore equal.

This test yields an exact [growth constant for the entire atom
alphabet](terminal-atom-growth.md). The packed component visits
only a subset. Counting its distinct atoms does not yet count
their multiplicities or the order in which they occur.

## Measuring the packed alphabet

Call an atom **located** if we also record the length of the
removed X. At fixed n this determines the mass of R too. Count
consecutive pairs of located atoms in cyclic FN order, including
the last-to-first step. The peak is the greatest multiplicity
of any one directed atom, pooling all locations.

| n | Vertices | Full width | Atoms | Located | Pairs | Peak |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 44 | 20 | 30 | 31 | 43 | 8 |
| 21 | 699 | 8 | 15 | 15 | 23 | 191 |
| 24 | 64 | 4 | 7 | 7 | 10 | 28 |
| 28 | 1152 | 10 | 43 | 43 | 69 | 442 |
| 30 | 692 | 8 | 26 | 26 | 38 | 494 |
| 31 | 24900 | 46 | 1297 | 1438 | 2541 | 3650 |
| 34 | 3492 | 2 | 7 | 7 | 10 | 3286 |
| 35 | 51406 | 10 | 1404 | 1664 | 2833 | 15032 |
| 40 | 2199 | 10 | 278 | 311 | 499 | 154 |
| 47 | 5224268 | 34 | 48492 | 61959 | 158424 | 1880792 |
| 50 | 111644 | 2 | 990 | 1130 | 2418 | 71656 |
| 69 | 168414 | 2 | 1187 | 1447 | 2938 | 29200 |

At widths 34, 50 and 69 the only full-width directed moves are
the two orientations at the packed N edge. Where the pair count
exceeds the located count, some located atom has multiple possible
successors **on the packed lap itself**. Also the atom in its own
width need not be a packed vertex there. For example width 28
has 33 distinct smaller atoms. Only three of them belong to
their respective packed components.

The [measurement](terminal_atom_measure.cpp) scans an inverse
ordinary lap from the packed root, keeping the latest time each
site was positive. Use the [section](terminal-section.md) with
the vertex names reflected by F. A mark associated to v now
has row pre(v) followed by ℓ ones. For a nonempty code it is

    z || (a+2,0) || K(c[1:]) || 0 || 1^ℓ,

and the empty code gives z || 20 || 1^ℓ. This follows from
the definitions of K and pre. To test a candidate, remove the
terminal bit if it is one, locate the last prime, check for a
zero after its head, and check a+1 ticks of forward silence at
the end of z. The latest positive times give that test at once
since the cut is balanced.

With this naming the **forward** mark after v is u=FNv. The
tick distance is t(Nv)=λ(v)−f(u) by (2) of the
[extension rule](terminal-lifts.md#the-two-extensions-of-an-edge).
Thus the previously seen mark in inverse order supplies the
deadline λ(v). The same latest times through site |z| find the
last missed site. The full row can be used in place of z in this
test. At a balanced candidate the hit times agree up to the
first hit. If a later, unbalanced site misses in the full row,
the rightmost such miss through |z| must still be balanced.
Indeed the sites between it and |z| activate by their earlier
deadlines. A prefix deficit in that intervening word gives a zero after a balanced prefix or
a leading zero, which stays zero even with arbitrary data on
the right. In the initial scan back to the root, no required
past history is missing. To have positive mass after a tested
site in inverse time starting from the root, that site must
already have been positive.

An N edge is external exactly when the terminal bit changes
somewhere between these two marks, checking both endpoints.
This follows from the intervals of ones in the section proof.
Otherwise the largest length of the prefix before the last prime
between the marks is |P|. In inverse order each release increases
the prefix by one, and after the attachment the prefix can only
decrease until the next mark. The maximum is reached at the
failure, and is the same at the two ends of N. This yields
k=|P|−|z|. Only k entries of U applied to the displayed K word
are needed. The retained code determines the remaining zero
padding by its surplus. The program stores exact words as keys.

    g++ -O3 -std=c++17 terminal_atom_measure.cpp -o /tmp/atom-measure
    /tmp/atom-measure 69 1125011 --detail
    /tmp/atom-measure 47 21589350
    python3 -m unittest test_terminal_atom_measure

The [checks](test_terminal_atom_measure.py) compare the histogram
and all aggregate counts against the two matching formulas at
every width from 2 through 30. This is a measurement by literal
traversal. All the counts above include both orientations when
the N edge is a nonloop.
