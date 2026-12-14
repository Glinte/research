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
