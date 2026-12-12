# Independent choices in the reverse native transfer

Given a cyclic profile for even rank m+2 with contact, count
possible contacting profiles for rank m. This is the reverse of
the [block rule](cut-time-native-blocks.md), still local to two
ranks. It allows arbitrary (even nonprimitive) periods with a fixed
time origin. The [code](cut_time_inverse_blocks.py) also works
on a binary concatenation program for the supplied profile.

We assume m>=2 even. A profile here is a moving U,D,J word with
position in the allowed range, maximum the terminal site, each
visit to the maximum following a D, and the usual move parity in
either of the [native sectors](native-arch.md). Positions are
zero based, D moves right and U left. Fix the phase of the sector
from the given word.

## Grouping

Tokenize every DU and every JJ, pairing J's from the start of
each run. J runs have even length. Leave singleton D and U.
Use the order

    singleton D  <  token  <  singleton U.

Cut whenever this order strictly decreases. This partitions the
word into groups

    D^a T_1 ... T_g U^b          T_i in {DU, JJ},  g>=1.

No group can lack a token, since the peak of any D run followed
by a U run has already been tokenized. If the word consists
entirely of tokens, use one group with a=b=0.

For a group starting at site B call C=B+a its token level.
Both endpoints B and C-b must be between 0 and m-2 inclusive,
or there are no predecessors. Subject to this test, make one
of the following two choices independently for each group.

1. **Proper.** Require a,b>=1 and 1<=H=C-1<=m-1. Choose any
   primitive leftward excursion P from H, staying nonnegative,
   of length 2g. Write the rank-m segment

       JJ D^(a-1) P U^(b-1).

2. **Empty.** Require all tokens JJ and C<=m-1-[g>1].
   Write the unique rank-m segment

       JJ D^a (JJ)^(g-1) U^b.

To prove necessity, consider each output block from the forward
rule. No DU straddles a block boundary and all DU occurrences
are slot choices. Every output block contains at least one token,
and has no decrease in the displayed order. Thus a group consists
of whole blocks. If any one of these is proper, it starts with
a singleton D and ends with a singleton U, so it already takes
the entire group. If all are empty they have one JJ token each.
Only the first may start with D and only the last may end with U.
The site tests follow because the two ranks coincide at each
block boundary and rank m cannot have a J at its maximum.

Conversely, construct rank m with these substitutions. Position
at each group boundary is unchanged. Every selected block fits
the site bounds. The move parity follows from equal starting
position and duration, and all J runs being even. The child
reaches m+1, forcing a proper choice with H=m-1 and a DU token.
Thus the constructed rank m reaches m-1 and the forward rule
regenerates the supplied word. The proper and empty constructions
are distinct even when g=1. For example, with g=1 they have
different initial D run lengths after the JJ. With g>1 the
number of J's distinguishes them. This proves independence.

## Counting

Let M(H) be the adjacency matrix of the H-vertex path. Each proper
choice has multiplicity

    c(H,g) = (M(H)^(2g-2))[0,0].

Indeed, removing the opening U and closing D leaves a walk in
0,...,H-1 starting and ending at H-1. Adopt the value zero for
any failed site or slope test. With variable z marking the number
of empty blocks, the answer is the product over groups of

    c(H,g) + [empty choice allowed] z^g.

Thus a given word can have exponentially many local predecessors.
For example at m=4 each copy of DDDUUUDJJU gives the factor 1+z.
This construction leaves open which upper and lower words can
extend through all the other ranks.

Reflection symmetry is an optional additional constraint. Suppose
the child positions satisfy s(t)=s(-t). For the parent impose
r(t)=r(2-t). Reflect groups by reversing their order, reversing
their letters and exchanging D and U. This preserves the grouping.
For a reflected pair of groups use the first group's factor with
z replaced by z^2. For a fixed group use its ordinary factor but
replace the proper multiplicity by

    sum_j (M(H)^(g-1))[0,j].

Indeed, remove the first JJ of every constructed segment. The
remaining portions occupy the intervals between these pairs.
Reversal with the two-tick shift maps those intervals exactly
onto their reflected counterparts, and the pairs to the pairs
at the corresponding boundaries. A fixed proper segment thus
requires a symmetric primitive arch, determined by its first
half. This explains the shorter matrix power. The formula requires
a supplied reflection of the cyclic word.

## Compressed evaluation

For the unreflected product, label each letter with its phase in
the order above. Each letter of a DU or JJ token receives the
middle phase. A single letter of lookahead and lookbehind suffices.
At each program node compute summaries for the neighboring letters
needed in its occurrences. Store the first and last partial groups
and a multiset of complete internal groups, each marked by starting
site relative to the beginning of that internal portion, a,b,g
and the presence of a DU. Count individual token letters rather
than full tokens until a group closes.

A concatenation creates at most two complete groups, splitting at
the seam exactly when its phase decreases. Add the multisets
after shifting the second by the preceding displacement. The
cyclic seam uses the same rule. Normalize all starting sites
by requiring the maximum of C+[any DU] to be m+1.

For a program of size q and expanded length p this takes polynomial
bit cost in q,m,log(p+2). Indeed only O(q) new group shapes arise
and each has O(m) possible offsets at a node. All multiplicities
fit in O(log(p+2)) bits. The product at supplied z modulo an
integer uses binary matrix and scalar powering with additional
polynomial dependence on the bit lengths of z and the modulus.

Run `python -m unittest test_cut_time_inverse_blocks`. Tests compare
against all profile pairs through period ten at lower ranks
2,4,6, and exercise both a long primitive and a long repetition.
