# Filtering the packed section word across widths

Let \(C_n=c_0\ldots c_{J-1}\) be the packed inverse lap at
width \(n\ge17\), sampled at the [sixteen-zero visits](rank-charge-head.md).
At visit \(S_j\) the head is \(16+c_j\), followed by at least
sixteen zeros. Start at the packed root, so \(S_0=0\),
\(c_0=n-16\) and \(S_j-S_{j-1}=466+c_j\).
For a finite word W put
\[
 g(W)=\max\left(1,\max_{k\ge1} N(W,k)/k\right)
\]
where N counts distinct nonwrapping factors. Taking a cyclic word
instead increases this by at most one.

We define a shorter word \(V_n\) by discarding two forced margins
and replacing all maximal matches to earlier openings in the middle.
The bounds are
\[
 \begin{split}
 g(C_n)&\le \operatorname{poly}(n)\max_{17\le m\le n}g(V_m),\\
 g(V_n)&\le \operatorname{poly}(n)g(C_n).
 \end{split}                                                     \tag{1}
\]
In particular a uniform subexponential bound on the filtered words
is equivalent to one on the packed section words. There is no
separate hypothesis on the complexities of their dictionaries.

## The dictionary comes from strictly smaller packed widths

Write \(H_q\) for the time to erase the all-one row of length q
under ordinary sweeping with deletion of a terminal singleton.
The [restart identities](rank-section-restarts.md) give
\(S_{d_q}=H_q-451\) for \(16\le q<n\), with \(0\le d_q<J\).
These radii are nondecreasing by prefix coupling, with
\(d_{16}=0,\ d_{32}=4,\ d_{64}=935\) when available.
At any visit with at least q consecutive zeros after the head,
the excesses on **each** side, read outward, begin with
\(F_{d_q}=c_1\ldots c_{d_q}\). The central excess is at least
\(q-15\) by the Catalan inequality.

For each distinct positive radius d take the least q giving it
and set \(h_d=q-15\). Then
\[
                 F_d=C_q[1:d+1],\qquad \max F_d<h_d.           \tag{2}
\]
The slice excludes the root. Width q itself has only \(q-1\)
zeros after its packed root, so applying the depth-q restart
directly at this width would be invalid.

To prove (2), compare widths q and n at their packed roots.
Under [retiming](crossing-duality.md) their ordinary rows
start at \(1^q\) and \(1^n\). Up to but excluding tick \(H_q\),
the eroder at width q is a nonempty prefix of **both** ordinary
rows by [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling).
Thus their ordinary heads agree on being singletons. This is the
bit \([x_1(t)=0]\) in the inverse trajectory by the
[local reset](rank-section-restarts.md#the-local-reset). Since
\(x_0(t+1)=1+x_0(t)[x_1(t)>0]\), both inverse heads reset to
one at tick 1 and agree from then through tick \(H_q\).

Visits are precisely the ticks where the head is at least 17 and
resets to one on the next tick. Indeed, after a visit the initial
ramp has head one, the autonomous part has first-sixteen mass
sixteen, and from offset 451 the head increases by one each tick
until the next visit by the [section response](rank-charge-head.md#two-marked-charges-per-visit).
Hence all d visits through \(H_q-451\) agree. There is no return
at width q during this interval by the [period lower bound](erasure-front-counterexample.md)
\(p_q\ge H_q+q-1\). This proves the slice equality. Even the
root excess at width q is only \(q-16\), proving the strict bound.

The same peak test converts a grammar for the inverse head into
one for C at constant overhead per join, by checking the seam
and emitting the excess only at peaks. Conversely each excess
specifies the head segment from just after the previous visit
through its own visit, of length \(466+c\). Rotating at the
root gives the original head. Thus (1) also controls the head
up to polynomial factors.

## Filtering and decoding

Take \(D=d_{n-1}\) and \(F_0\) empty. Delete the root and the
union of the two margins \(F_D\) and its reversal, leaving
\[
                      W=C_n[1+D:J-D]
\]
with crossed limits giving the empty word. At each position j of
W, with excess c, take the largest available positive d such that
\(c\ge h_d\) and the whole centered interval lies in W and reads
\(F_d^{\rm rev}\ c\ F_d\). Fall back to zero. This uses only
excesses and allows matches even without a genuine depth-q reset.

Keep the inclusion-maximal intervals \([L_j,R_j]=[j-d,j+d]\).
Their two endpoints increase strictly in center order, and they
cover W since every position had a candidate. Record
\[
                        (c,d,R_j-R_{\rm prev})
\]
for each retained center, using zero-based positions and initial
\(R_{\rm prev}=-1\). These triples form \(V_n\). To recover W,
concatenate the indicated length suffixes of the centered words.
Prepend the root and \(F_D\), then append the unused part of the
reversed margin. The header consists of J and the table of radii
and widths q, with \(O(n)\) fields of \(O(n)\) bits each, since
the packed lap has length at most \(4^n\).

## Grammar costs

A binary straight-line grammar of size s gives \(g\le s+1\)
by counting factors crossing joins. Conversely the
[phrase and balanced grammar bounds](local-history.md#4-bounding-the-number-of-phrases)
give size \(\operatorname{poly}(n)g\) and height \(O(n)\)
for our words. A prefix or suffix cut, and a point edit,
require at most one new join per height, without increasing
height, by copying the boundary path and omitting empty children.

For the first inequality of (1), build grammars in ascending
width order. Keep a reversed twin of every rule at constant cost.
By (2) each new dictionary entry takes just a cut of a previously
built word. In a fresh balanced grammar for \(V_m\), replace
each distinct terminal by the corresponding suffix of a centered
word. Add the margins and root. Height increases by \(O(n)\)
per width, so it remains \(O(n^2)\). The new cost is polynomial
in n per input rule and per header field. Summing these costs
uses sharing across widths even when a template is used many times.

For the reverse inequality start with a balanced grammar for W
cut from one for \(C_n\). Annotate each symbol with its largest
matching radius bottom up. At a join, newly valid intervals must
cross the seam. For each d there is at most one such match with
center on each side. Indeed those centers on one side would be
within distance d of one another, whereas (2) forbids a second
letter at least \(h_d\) that close to the center. Thus at most
\(2n\) point edits per join suffice.

Finally compute the maximal list for each node of this annotated
grammar, allowing the annotated intervals to extend outside
the node. For centers \(a<b\) on opposite sides, b contains a
exactly when \(L_b\le L_a\), and a contains b exactly when
\(R_a\ge R_b\). Therefore cut the suffix of the left list with
\(L\ge\min L_{\rm right}\) and the prefix of the right list with
\(R\le\max R_{\rm left}\), taking both extrema before cutting.
Join the survivors and repair the first surviving right difference.
At each node measure its first difference from the position just
before the node. These operations preserve the height bound and
cost polynomially many new rules per annotated rule. The root
list spells \(V_n\). This proves (1).

## Remaining branch count

For cyclic \(V_m\) let \(B_m(k)=N(k+1)-N(k)\), with \(N(0)=1\)
and empty words assigned zero branching. By telescoping and the
[periodic branching bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length),
uniform subexponential growth of \(g(V_m)\) is equivalent to that
of \(\max_k B_m(k)\). Hence exponential head complexity would
force exponential branching on a filtered middle at some
\(m=\Omega(n)\), since \(|V_m|\le4^m\).

This leaves the branching of surviving sequences open. Even the
length saving can be small. The [checks](rank_section_filters_tests.py)
give 791 survivors from 816 visits at width 41 and 1947 from
1972 at width 56. They also verify the 935-letter width-64
dictionary entry against the width-65 opening and exhaustively
check the merge on small interval families. The proof bounds
description sizes given the words and headers. It does not
construct the filters from n alone.
