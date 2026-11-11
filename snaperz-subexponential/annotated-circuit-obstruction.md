# Support annotations obstruct even single-horizon prefix circuits

The [stopped-prefix reduction](root-return-circuits.md) leaves a specific
construction target: a small circuit for one horizon C_n, with w=o(n)
remaining suffix cells. The earlier transfer-rank obstruction applies
to a uniform automaton. The following result also applies to a circuit
constructed for **just that one horizon**, if it carries the prefix's
zero/nonzero mask at each real step.

Let g_cat be the number of binary concatenation nodes in such a circuit,
and let B=C_(w+1). For n>=3,

    p_n <= (2n-5) (g_cat B^2 + 1).                       (1)

Thus a subexponential-size annotated circuit with w=o(n) would imply
that literal canonical simulation is already subexponential. This class
cannot change the exponential/subexponential classification of counting.
No exponential growth of p_n is assumed or proved.

The result permits arbitrary circuit sharing and depth, arbitrary
nonnegative choice families, and a horizon chosen specifically for n.
It does not require a uniform one-step model. It does not cover circuits
carrying only boundary information, arithmetic rules that generate varying
annotations without expanding them into this circuit format, or separate
unsynchronized grammars for the individual coordinates.

## 1. The representation contract

Fix k=n-w with 1<=k<n and a horizon H>=p_n. Use an acyclic circuit with
one-symbol terminals, binary concatenation, binary union/addition, and
an optional empty word. Each real terminal records

    (f,e,s),

where (f,e) is the exact boundary flux/requirement letter and s is the
k-bit support mask of the prefix **before** that physical sweep. Padding
is the distinguished symbol # and has no physical support frame.

Every generated annotated word must be a valid stopped k-cell prefix
path from (n,0^(k-1)), with accurate support annotations and the width-n
Catalan/mass constraints. It stops at the first positive return to that
prefix and then pads to H. At least one word must be compatible with
the actual physical suffix. Coverage of all possible partial paths is
unnecessary. Multiple derivations of the same word are allowed: the
proof only needs existence of a compatible path.

Binary repetition is ordinary shared concatenation and is included in
g_cat. A terminal containing a separately compressed block must have
that block's grammar nodes charged too. There is no free unbounded
annotation generator hidden in a terminal.

## 2. Extract one full support word without expanding the time axis

Use the B suffix states Q_w and the exact partial transitions from the
previous suffix theorem. A real terminal (f,e,s), read at suffix state
q, outputs the full n-bit support mask

    s || support(q)

and moves to the suffix state determined by (f,e), when valid. Padding
is allowed only from 0^w to itself and outputs the empty word.

For each circuit node v and each pair q,r in Q_w, record whether some
word of v takes q to r. For each true pair also retain a straight-line
grammar generating the output of **one** such run:

* a real terminal supplies one full-mask symbol;
* # and the empty word supply no mask symbols;
* a union chooses any child witnessing the same pair;
* a concatenation chooses an intermediate suffix state a and joins the
  already constructed witnesses for q->a and a->r.

There are at most B^2 pairs per circuit node. Feasibility takes
O(g B^3) Boolean operations using ordinary matrix products. Crucially,
at most one output concatenation is created for each true pair of each
input concatenation node. The entire extracted grammar therefore has
at most

    s_cat <= g_cat B^2                                  (2)

concatenation rules. Union nodes only select aliases. Empty outputs can
be erased without adding rules. Sharing identical output rules can only
decrease this bound.

At the root pair 0^w->0^w, the represented prefix and suffix form a full
physical trajectory from R_n. The first-return guard fixes its real part
to the primitive canonical lap. All padding is erased. Hence the
extracted word is precisely the p_n support masks at phases
0,...,p_n-1. There is no need to compute p_n before extraction.

This is an elementary grammar/finite-automaton product construction.
General compatibility results for finite-state transductions on
compressed strings are established in [Bojańczyk and Lohrey, ICALP
2026](https://doi.org/10.4230/LIPIcs.ICALP.2026.170). The state-dependent
bound (2) and its application here are proved directly above; no claim
that the general closure technique is new is needed.

## 3. Apply support-history separation

The [support-history theorem](support-history.md) proves that h=2n-4
consecutive masks distinguish every width-n Catalan state, for n>=3.
If p_n>=h, all p_n cyclic length-h windows of the canonical mask word
are distinct.

A binary grammar with s_cat concatenation rules has at most
s_cat(h-1) distinct length-h substrings. Assign a substring to the
lowest concatenation boundary crossed by one occurrence and its crossing
offset. There are at most h-1 offsets per rule. Doubling the word uses
one extra concatenation and contains every cyclic window. Therefore

    p_n <= (s_cat+1)(h-1).

If p_n<h, the same inequality holds trivially since p_n<=h-1. Combining
with (2) proves (1) for every n>=3. Since B<=4^(w+1), its asymptotic
consequence is

    p_n <= poly(n) (g_cat+1) exp(O(w)).                   (3)

This is a no-asymptotic-advantage result for the specified representation,
not a lower bound on unrestricted scalar algorithms. Signed cancellation
of invalid prefix histories is not covered by a circuit whose generated
terms must themselves be valid annotated prefixes.

## 4. Exact context enumeration is restricted too

A more direct obstruction applies to a validator that explicitly records
exact prefix entry states for real-terminal occurrences. Let E be the
number of distinct recorded pairs (terminal node, prefix entry state)
needed along an accepted primitive lap. For each such pair there are
at most B possible suffix states. The p_n full states on that lap are
distinct, so

    E B >= p_n.                                         (4)

Consequently a subexponential enumeration of exact validation contexts
with w=o(n) again implies a subexponential physical period. A short bare
boundary circuit does not get a cheap soundness certificate merely by
memoizing its applications to all exact prefix states encountered.

Equation (4) concerns enumerated contexts. A symbolic proof that covers
many entry states at once, without listing their values, is outside it.
Likewise, (1) does not automatically apply to a bare boundary circuit:
adding accurate support annotations may require a much larger circuit.

## 5. Separate coordinate grammars are a real escape from this bound

The annotation theorem requires a joint support mask at every real
symbol. Separate grammars for individual coordinates can be much smaller.
This distinction cannot be erased by assuming a cheap synchronized merge.

For r>=1 and 0<=t<2^r, let b_j(t) be bit j of t. Form the width-2r state

    x(t) = (2-b_0(t),b_0(t), ..., 2-b_(r-1)(t),b_(r-1)(t)).

Every state is a concatenation of roots R_2=(2,0) and pairs of R_1=(1),
so it is Catalan and erodible. Its even-position support coordinates are
constant one; odd-position coordinate j is

    (0^(2^j) 1^(2^j))^(2^(r-j-1)).

All 2r coordinate words have a shared grammar with O(r^2) nodes, using
binary repetition. Yet all 2^r joint masks are different. A grammar for
the mask word needs at least 2^r terminal symbols and 2^r-1 concatenation
rules. For the time-major binary serialization, its 2^r aligned length-2r
substrings are distinct, forcing at least ceil(2^r/(2r-1)) concatenations.

This is an unconditional compression-format example. The listed states
are **not asserted to be successive Snaperz iterates**. It demonstrates
why the annotation lower bound does not extend to independent coordinate
grammars without another argument.

Nor is compatibility testing between arbitrary compressed coordinate
words automatically easy: computing the Hamming distance between two
SLP-compressed strings is #P-complete, as proved in [Lifshits, CPM 2007,
Theorem 1](https://ii.uni.wroc.pl/~aje/WordEq2015/papers/Lifshits.pdf).
That general classification is not an unconditional time lower bound for
Snaperz-generated words. A useful coordinate-grammar route needs special
structure that permits the local gate constraints to be checked and the
required histories to be constructed efficiently.

## 6. Revised construction target

The root-return reduction remains valid, but a small circuit together
with explicit time-aligned support annotations cannot provide the desired
asymptotic improvement. The remaining candidates must avoid that format:
for example, boundary-only families with a symbolic validity proof,
arithmetic annotation rules with an efficient verifier, or separately
compressed coordinates with a proved compatibility algorithm.

Another finite improvement in support-annotated compression is not the
next target. The missing work is a controlled construction and verification
mechanism for one of the surviving interfaces, or a broader obstruction
that actually covers it.
