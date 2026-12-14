# A finite graph synthesizes arbitrarily long gap clocks

Use the [local clock identities](gap-clock.md) at n>=2 with
N=n-1 gap positions. Write q for the coefficient ring size
(as implemented, integers modulo q or a binary field). Consider
**all** register clocks with at most d live states
per cut, including the flag for the all-zero prefix. There is
no supplied upper bound on the gap letters. Sections 1–5 handle
finite domains. Section 6 proves the same bound for infinite ones.

**Theorem.** A graph constructible in

    exp(O(d log(d q)))                                      (1)

bit operations decides existence of such a clock by a walk with
N transitions. Any accepting final edge gives the correct defect P.
In particular, the defect or a report of nonexistence can be obtained
in (1) times poly(log n). Constructing a witness uses an additional
polynomial factor in n. Larger noncanonical domains are allowed.
The graph is independent of n, even though the transition tables of
a witness at every position can be different.

For enough small moduli and field elements this would compute the
physical count in subexponential work if d=o(n/log n). **This width
bound is open.** There is an obstruction from the largest canonical
particle gap, described below. For finite domains d=4 fails to obtain even the
period residue modulo two at any n>=5. Infinite domains remove
this obstruction for every even n.

## 1. Sufficient information at a cut

Consider the minimal classes for a given partial h as in the
[exchange construction](gap-clock.md). A state reached by a
nonzero prefix can never be the flag state 1. For a letter a>=2
at an internal position, write

    X_a(s)=(x,f),        Y_a(s)=(y,g)

for the two destinations and offsets. These transitions reject
together. For live transitions, the triples (x,y,f-g), taken
over **all** s and a>=2 at this position, form the graph of a
partial bijection between x's and y's with one weight per pair.

Indeed let F' act on the rest of the input. The first gap a>=2
is inert, so the suffix formula for X gives

    R_x(z) + f = R_y(F' z) + g - u^|F' z|.                 (2)

The root correction vanishes. The equality includes the domains.
As F' is bijective, fixing either state determines the other up to
translation, hence exactly by minimality and the nonzero flag.
Evaluating on any live continuation then fixes f-g.

Store the full X,Y tables for letters 0 and 1, plus these triples
for all higher letters. This is the profile at a cut. In (3) of
the local identities, an old letter a>=2 requires only

    Y_b(x) and X_b(y) agree on destination and rejection,
    offset(X_b(y)) = offset(Y_b(x)) + u^(-b) (f-g) if live. (3)

So every adjacent identity depends only on the previous profile
and current tables. There are at most (d q)^O(d) profiles.

## 2. A finite alphabet is automatic

Take a solution with the smallest possible finite domain among
the allowed solutions. Minimize its states by residuals and split
off the all-zero flag. At each position, view X_b(s) and Y_b(s)
as distinct variables. Equations with the **preceding** position
link variables whose live statuses must match. These links come
from (3) and

    X_0 Y_0 = Y_0 X_0,
    X_1 Y_b = Y_0 X_(b+1),
    Y_1 X_b = X_0 Y_(b+1).                                 (4)

The first letter in each product is from the preceding position.
An already rejected preceding edge forces the opposite variable
dead if present. At the first position use X=Y instead.
For b>=2 also join X_b(s) to Y_b(s). These extra links are
valid by (2), and at the last position by the right boundary.

Every live variable lies in a component touching b<=1.
Otherwise reject the whole component. This preserves (3),(4).
It preserves every identity with the **following** position too,
since for a high letter both colors at that same source and
letter were removed together. The boundary rules still hold.
The root survives. At least one live Y edge was removed, and
in a minimal presentation its source was reachable and its
destination had a live suffix. Thus the new domain would be
strictly smaller, a contradiction.

Let m be the number of source states at this position. A live
component reaching letter L>=2 has a path from letter one to L
staying at letters >=2 after its first step. It visits all levels
1,...,L by (4). Record one source state at each level, using
successive first hits. If one repeats at levels b<c, the intervening
path can be shifted up by c-b, and then shifted up again without
limit. Indeed all links used on the path continue under positive
translation by (3),(4), except possible color links at level one,
which are unnecessary since we start at the last visit to one.
At a high level either starting color is available by the extra
links. The translated links still equate live statuses, regardless
of their weights. This would give infinitely many live letters,
impossible with reachable sources and finite domain. Hence

    L <= m <= d.                                            (5)

One can thus search with a uniform alphabet 0,...,d at every site.
The argument also applies with supplied finite bounds, which only
shrink when edges are removed. Check (4) also into letter d+1,
where the new variables are dead. The proof uses finite support
in an essential way.

## 3. Generating a layer within the profile bound

Given a previous profile, all numerical constraints (3),(4) on
the new layer are links. On live edges each identifies two
destinations and relates offsets by

    f_j = u^e f_i + c.

Interior exponents e are zero. At the last layer add the right
boundary links as well, omitting the defect equation at source 1
with output letter zero, which reads P. Force the two zero-letter
edges at source 1 live with offset zero, using h(root)=0 and
the zero-prefix normalization. The two letter-one edges there
are live too. For Y this follows from the initial expansion
0^(N-t)1^t. For X the reversed prefix scan on 0^(i-1)1 gives
10^(i-1), a prefix of the inverse neighbor of the root.

Propagate each numerical component from a single destination and
offset, testing every consistency equation. An inconsistent live
component must reject. At the last layer a component not forced
live may be rejected in full, since the right boundary is already
included. For an interior layer first try all possibilities on
components meeting the low letters. There are at most 4m of them.
Order the rest so that each has a previously treated neighbor
across a high-letter color link. Such an order exists by Section 2.

For a **fixed** new partial bijection with weights, the label at
that neighbor forces the next label uniquely by (2). Therefore
at every stage the number of consistent partial assignments is
at most (d q)^O(d), counting all choices of low components and
all partial bijections. The [code](gap_search.py) creates the
bijection as needed and tests the forced matches as it goes.
There are O(d²) variables, with at most 1+d q candidates for one
component before testing the matches. This proves (1) for the
whole graph, including edge construction.

States are numbered at first use, with the first incoming offset
normalized to zero by choosing the additive constant of the new
residual. All states have live continuations in both colors by
the suffix formula, and are reached in both colors since reversing
the prefix gates permutes the prefixes. Two nonflag rows with
identical destinations and identical offsets up to translation
are unnecessary. Here translation means a common difference of
u^a f_a over the live letters a. For X rows this test follows by
composing with the suffix permutation, just as in (2). These
prunings preserve at least one minimum-domain solution. They are
not needed for the soundness of any accepted certificate.

Start from the left boundary, move between profiles, and finish
with the right boundary. Any two paths reaching the same profile
have the same continuation conditions. Keeping one witness per
profile is enough. For just existence and the readout, Boolean
matrix powering tests lengths in binary and then one can inspect
a reachable final edge. All accepting paths have the same readout
by (1) of the clock theorem.

## 4. A gap lower bound independent of the search

In particular, at every position b on the root orbit the largest
gap there is at most the number of states at the preceding cut
of any finite-domain clock. A direct argument even covers
**linear** models of the domain indicator, allowing arbitrary
fields. Fix the position and let B(p) be the largest possible
letter after prefix p anywhere in the invariant finite domain.

For a prefix p of length i, write v=F_i^(-1)p, using i letters
and the free end toggle. Put delta=|p|-|v| in {-1,0,1}. With
an empty prefix use v=p and delta=0. When a>=2,

    F^(-1)(p a z) = v (a+delta) F'^(-1)(z).

The high gap is inert on the right, and when reversing the
left edge supplies exactly the free end for p. This includes
the case of an empty suffix. Thus if B(p)>=2,

    B(v)=B(p)+delta.

Indeed the right side is attained, and a larger letter would
invert the same prefix operation at a still higher input letter.

Now follow an inverse canonical path from a gap of size L down
to one, which occurs before zero since each high step changes
it by at most one. The maxima B follow the actual gap plus one
constant offset. There are at least L different maxima along
this path. Choose one row prefix per maximum, and a witnessing
suffix starting at that maximum. The resulting L-by-L matrix
of domain indicators is triangular with diagonal one. Its rank
is L in every field. This bound requires no knowledge of the
other accepted cycles. It does not impose any condition on
values assigned outside a Catalan-only promise unless those
values form a finite-support invariant.

## 5. Calculation and scope

The compiler uses field sizes q<=2n for (2) of the clock theorem
and ordinary modular clocks at u=1 with moduli through 2n+1.
The [CRT bound](residue-program.md) makes these sufficient if
all searches succeed. A missing certificate produces no guessed
count. With d=3 the four complete controls are

| n | period | epsilon | pulses |
| --- | ---: | ---: | ---: |
| 1 | 1 | 0 | 1 |
| 2 | 2 | 1 | 3 |
| 3 | 5 | 0 | 3 |
| 4 | 6 | 1 | 9 |

For d=4, modulus two, u=1, enumerate the **sets** of reachable
profiles after k internal positions, beginning at k=0. Their sizes
through k=18 are

    1, 1, 51, 42107, 3576, 1970, 1880,
    1908, 1869, 1908, 1874, 1908, 1869,
    1908, 1874, 1908, 1869, 1908, 1874.

At k=19 the entire set equals that at k=7. A final step is
possible only from the first three sets, giving n=k+2 equal
to 2,3,4. Run `python gap_search.py` for this calculation or
`python -m unittest test_gap_clock test_gap_search` for the
smaller controls. These check the pruning and exchange equations
also against full-lap programs through width sixteen. No large-n
width upper bound follows from these controls.

## 6. Removing the finite-domain hypothesis

**The same synthesis bound (1) holds over arbitrary domains.** No
periodicity of the transition tables is assumed. The algorithm finds
ultimately periodic tables whenever a solution exists. Use
`search(n, weights, d, unbounded=True)` in [the compiler](gap_search.py).

First choose an inclusion-minimal domain. For fixed N, d and ring
there are countably many table entries, each in a finite set. Every
exchange identity, boundary rule and word acceptance test involves
finitely many of them. Enumerate the words. At each step require
rejection of the current word if this is compatible with all previous
choices and a valid clock. All these decisions hold simultaneously
for some clock by taking a diagonal subsequence of the finite-stage
witnesses. Its domain is inclusion-minimal. This is only an existence
argument. Minimize its states by residuals as in Section 1. By the
deletion argument of Section 2 every live component still touches a
low letter. At the final layer each live component must even touch
a forced entry, as all right boundary constraints are included there.

Fix a previous profile with m states. For a high column b>=2,
tie the two colors at every source, and complete the new partial
matching arbitrarily to a weighted permutation of all d-1 nonflag
destinations. It determines either color from the other, sending
death to death. At the final layer use the single pair (1,1,-1)
for the difference X minus Y. Once the low columns and this
matching are fixed, the remaining columns are forced as follows.

* Consider source sites at heights b,b+1,... . Identify the two
  colors at each site for connectivity only. Ignoring prior dead
  edges, the same-height links (3) and adjacent-height links (4)
  are translation invariant. Some incident variables are separately
  required to reject by a dead edge. Check these constraints when
  their columns are produced.
* At height b, the equivalence relation of connectivity using paths
  rising at most h levels stabilizes by h=m. At h=0 use horizontal
  closure. For the next relation add all pairs with upward neighbors
  equivalent by the old relation and take transitive closure. This
  works by splitting a walk into excursions above its starting level.
  Equality at one step implies stability, and at most m-1 strict
  increases are possible.
* Start with the known column b-1. From each vertical link to b
  propagate the labels, including rejection, along a spanning forest
  in levels b through b+m. Each individual step is forced by the
  affine offset identity or the chosen matching. A bottom site missed
  by this forest cannot reach level b-1 by any path at all, so reject
  it. Discard the temporary upper levels. Test every equation inside
  b and across b-1,b, rejecting the candidate on any failure.

This rule recovers each column of the chosen minimum-domain solution
by induction. For soundness all equations are checked, regardless
of which forest was used. At the first position no high component
touches a low letter, so all high edges can reject.

Only the preceding column and b modulo the order of u are needed
for the next step. There are at most `ord(u) (1+d q)^(2m)` such
pairs. A repetition yields a periodic continuation with period a
multiple of the order of u, as required by the [verifier](gap-clock.md).
This includes a constant dead tail. There are at most (d q)^O(d)
choices of low columns and weighted permutations, proving (1).

The implementation first uses Section 3 on letters 0 through m+1,
leaving the upper boundary open. A component disconnected from
the low letters **in this strip** is discarded provisionally.
All retained live pairs constrain the matching. For the last layer,
every low letter connected to a forced entry is already connected
in this strip by the excursion argument at b=2, with at most m-1
strict increases. If the top column is dead there is no path
carrying a live label above it, so the resulting finite table works.
Otherwise recompute all high columns from scratch with each possible
completion of the retained matching. Row distinctness is tested only
on the resulting full tables. This precaution allows paths that
leave the initial strip before returning to an interior site.

### A strict improvement for one residue

With d=3, modulus two, u=1, the sizes of the incoming sets at
k=0,...,8 are

    1, 1, 39, 232, 38, 28, 25, 28, 25.

The set at k=9 equals that at k=5. The accepted widths n=k+2 are
three and **every even n**. Width two fails for all n>=4. At
d=4 the incoming sets repeat from k=7 with period 12 and give the
same accepted widths as d=3. Thus for n even and at least six the
infinite-domain search gives a three-state certificate where even
four states fail for finite domains. The parity itself also follows
from the [two alternating sectors](even-peak-contraction.md).

At d=3, u=1 each modulus q=3,...,7 accepts just n=2,3,4.
For each such q the incoming sets repeat from k=5 with period 2q.
Run `graph_audit(d, q, unbounded=True)` for the individual checks.
The [tests](test_gap_search.py) also reconstruct all high columns of
root-only clocks through n=16 from their low columns and matchings
over three coefficient systems.

## 7. A simultaneous width bound still survives

Let gap i reach L on the packed lap, where the gaps are numbered
1,...,n-1. Suppose a family of clocks at u=1, with possibly different
invariant domains, has integer moduli with least common multiple at
least the Catalan number C_n. **At least one clock needs width at
least L just before gap i**, even if its domain can be infinite.
The modulus witnessing this can depend on i and on the chosen lap
state. More precisely the bound holds for every modulus failing to
divide a particular smaller period T described below.

First, the period of any word on j-1 arbitrary gaps is at most C_j.
For a Catalan input this is immediate. Otherwise take the first index
k with prefix sum S>k. The preceding k-1 gaps are Catalan. The k-th
gap is at least two and stays so under inverse steps, since by
Section 4 the preceding gaps evolve by their own inverse sweep and
their sum stays at most k-1, with S fixed. The remaining j-k-1
gaps evolve independently. By induction the product period is at
most C_k C_(j-k) < C_j. The strict inequality follows by concatenating
Dyck words, which misses the single mountain of semilength j.

Write the chosen state as p L z. Let U and V be the separate
free-end orbits of p and z. Put

    T = lcm(|U|, |V|) <= C_i C_(n-i) < C_n.

For any v in U, w in V and a so large that |v|+a exceeds i, the
input v a w stays permanently separated at gap i. Here |v| denotes
the gap sum. Its period is exactly T, since the two factors evolve
independently and the intervening letter is determined by the prefix
sum. It misses the root. Summing the clock equation on this orbit
therefore forces rejection whenever the modulus does not divide T.

For such a modulus, define B(v) as in Section 4 with the suffix
restricted to **V**. Every nonempty maximum is finite. The proof
that B follows the gap until it reaches one is unchanged, since
both directions of the free suffix sweep preserve V. The same
triangular submatrix gives rank at least L. Some modulus fails to
divide T by the hypothesis on the least common multiple.

This also works for a field-valued invariant g with g(root)=1 if
a global function h satisfies

    h(Fx) - h(x) = g(x) - P [Fx=root].

In characteristic not dividing T, the permanently separated inputs
must have g=0. Taking B over the nonzero support gives a triangular
matrix with nonzero diagonal. No restriction on values off that
support is needed.

In particular the [gap-33 witness](peak-gap.md#larger-witnesses-by-a-packed-sweep)
forces width at least 33 in one period search at every n>=224.
No linear lower bound on packed gaps is known here. This obstruction
does not by itself rule out the required o(n/log n) estimate.
