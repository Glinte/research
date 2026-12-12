# Last-prime coordinates and a recursive balanced-cut return

One ordinary sweep factors into two sweeps of strictly smaller widths
and a move of a marked cut. The same factorization, truncated at a
chosen cut, computes the first positive return of **any** balanced
prefix. All cells beyond the first prime on its right can be excluded
from that return calculation. This includes arbitrary noncanonical
states, with no erosion or silence assumption.

## One marked cut

Write concatenation as || and let C_0 consist of the empty word. Wrap
the Dyck word of v in one matched pair to get

    P(v) = (v_0+1) || v[1:] || (0),    P(empty) = (1).

A prime has positive prefix surplus at every proper nonempty cut. It
has the form P(v), uniquely. Split off the **last** prime of a word in
C_n. This gives the bijection

    x = u || P(v)    <->    (u,v) in U_(m=0)..N C_m x C_(N-m),  N=n-1.

Equivalently, mark any balanced cut m of u||v in C_N. Denote the two
independent sweep permutations on this disjoint union by L and R, on
the left or right word respectively. Let s_i simultaneously exchange

    (a||(1), v)  <->  (a, (1)||v),             |a|=i-1.

These are disjoint transpositions at a fixed i. Execute the following
formula from right to left.

    A_n = R s_N ... s_2 s_1 L.                              (1)

Thus after a=L(u) is calculated, transfer its terminal one to the
front of v if present. Otherwise transfer all leading ones of v to
the end of a. Finally sweep the new right word. Indeed the exchange
with index m comes before the one with index m+1, so a transfer to
the left in cut index cannot continue. A move in the other direction
continues until no leading one is left.

Here are the gate identities proving (1).

    A((1)||P(v)) = P(A((1)||v)),
    A(P(v)) = P(A(v))                  if v_0 >= 2,
    A(P((1)||w)) = (1)||A(P(w)).

For the first identity the first gate pulls an extra unit and the
second site is cleared. For the second, the extra unit in the head
preserves the branch and stays in the head. In both cases the appended
zero on the right is inert because the terminal occupancy of a swept
Catalan word is at most one. For the last identity the initial push
leaves one at the first site and produces P(w) as the remaining input,
including the case of empty w. The empty inputs in the first identity
also give equality directly. Apply these identities starting immediately
after the sweep of u. If its terminal bit is zero, the boundary gate is
idle. If one, it starts the sweep on (1)||P(v).

Conjugating (1) by R gives R^(-1) A_n R = s_N ... s_1 (LR).
Before the exchanges, the cycles at m are products of ordinary cycles
of strictly smaller widths, with periods given by lcm. This differs
from the [first-prime product](split-return-product.md) for a
cancellation of a leading-one return. Here the exchanges are necessary
to recover the ordinary permutation itself.

## Truncate the exchanges to compute an actual first return

Start at x=u||P(v), with m=|u|. Let q be the first positive t with
prefix mass m at width m. There are unique a,w with

    A^q x = a || A(P(w)),     |a|=m,   |w|=|v|.              (2)

The transfer (u,v) -> (a,w) permutes this product at fixed sizes.
At every time 1 through q-1 the final cell is zero. Moreover the
permutation R s_m ... s_1 L on just the slices 0 through m returns to
its top slice for the first time at q with state (a,A(w)).

To prove this, follow the last-prime cut starting at m. Until its
first return to a value at least m, the state has no balanced prefix
at m. A transition from a smaller cut back up to or beyond m takes
only singleton transfers, so it actually makes m balanced. A first
step staying at m or moving up likewise preserves the contact. At
that return step stop transferring when m is reached. The unswept
right word is w. By the gate identities, completing the transfers and
right sweep is precisely the physical operation A(P(w)) to the right
of a. At smaller cuts the last prime has length at least two, hence
ends in zero. Existence follows from finiteness and invertibility.
Injectivity follows from first return on the balanced-cut section and
the two injective encodings at the ends of (2). Equal domain and
codomain sizes give surjectivity. Truncation does not assume that
every orbit of the truncated permutation visits its top slice.

Now append an arbitrary z in C_k. The first return time is unchanged
and the exact endpoint is

    A^q (u||P(v)||z) = a || A(P(w) || A^(q-1) z).          (3)

For each of the q-1 intermediate outputs the last site before z is
zero, so its gate into z does nothing and the latter sweeps separately.
On the final sweep the same prefix gates and singleton transfers up
to cut m take place. The residual suffix sweep includes the extra z
at its updated phase. This proves (3), including q=1. The intermediate
terminal counts are zero for an empty z and otherwise are those of
the q-1 independent suffix sweeps. Count the last output separately.

## Recursive evaluation and clock accounting

Write S(u,v)=(a,w,q). The following algorithm follows from (1).

    if u is empty, return (u,v,1)
    a = A(u)
    if a ends in zero, return (a,v,1)
    left = a[:-1]
    right = (1)||v
    q = 1
    repeat
        (left,right,t) = S(left,A(right))
        q += t
        if right begins with one
            return (left||(1), right[1:], q)

The first descent is to m-1. From then on, the truncated dynamics
at m and m-1 agree until s_m can transfer a singleton back. At each
return to m-1 the recursive output is taken just before that exchange
and right sweep. This proves the recursion, decreasing m even though
|u|+|v| stays constant.

At m=N and v empty, visits to the top are exactly terminal-one states.
Iterate S from u=(1)^N until the first return to that word. The sum of
q is p_n and the number of top visits modulo two is epsilon_n for
n>=2. Use epsilon_1=0. The uncached recursion makes exactly q calls
including its initial call, by the additive formula above. The
resulting algorithm still takes p_n calls, with O(n) coordinate work
per call and a stack of at most n calls. At a fixed recursion depth
no complete input repeats within a primitive lap, since it encodes
a different physical phase. Faster evaluation would require reuse
of smaller data or a way of combining many transfers.

Run `python -m unittest test_prime_slices`. The [implementation](prime_slices.py)
is checked against the ordinary sweep through width ten, literal
transpositions, both truncated and full first returns, suffix extension
through width nine and complete canonical counts through width 28.
