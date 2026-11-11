# A canonical root extension is a binary antiderivative

There is an exact test for when the ordinary canonical cycle at width
n+1 uses only its root among the arrows changed by the physical sweep.
The test needs the terminal-one runs of the width-n canonical orbit.
When it passes, both the next period and its entire terminal history
follow without constructing the larger orbit. The history transformation
is cumulative parity, or discrete integration over F_2.

This gives a constructive canonical extension, including familiar
consecutive period plateaus. Its iteration is now exhausted by the
[kernel classification](unimodal-return-kernels.md): the exact successful
source widths are 2,3,4,5,8,9,16,17, and the longest chain has four
extensions. General multi-exception return construction remains open.

## 1. The root and its two terminal ramps

Fix n>=2. Write p=p_n and

    w_t=(A_n^t R_n)_(n-1),       0<=t<p.

Its first one is at time n-1, and its last one is at time p-n+1.
Consequently w starts with exactly n-1 zeros and ends with exactly n-2
zeros. To check the last assertion, apply inverse gates from right to
left to R_n. After t inverse sweeps, 0<=t<=n-1, the rightmost occupied
cell is t and its occupancy is n-t. Indeed the next inverse gate at
that cell sends (n-t,0) to (1,n-t-1); all remaining inverse gates are
to its left. This also proves that the final descent to the root is
strict, with n-1 falling steps. The forward ramp is the familiar
R_n -> (n-1,1,0,...) -> ... -> O_n.

A falling rightmost position cannot be followed by a stay. A fall
leaves the last occupied cell with at least two units. On the next
sweep it is either pulled left or pushes right. This elementary fact
will identify the next exceptional arrow, not just a possible return.

## 2. An exact single-exception criterion

Use the surgery notation from [the factorization](payload-sweep-surgery.md).
At width n+1 the ordinary and physical arrows differ exactly at a
joined payload followed by a rise of the last piston. The root is one
such source. Its ordinary successor is

    B=(n,1,0,...,0),

which projects to R_n and has payload at position one. Follow this
physical lift until its first disagreement with the ordinary sweep.
The larger canonical cycle has exactly one exceptional source if and
only if that first disagreement occurs at R_(n+1).

Let L_1,...,L_k be the lengths of the positive runs of w. Then this
happens exactly in either of the following cases:

* k=1, with any positive L_1;
* k>=2, L_1 and L_k odd, and every intermediate L_i even.

In the first case an even L_1 gives p_(n+1)=p+1 and an odd L_1 gives
p_(n+1)=2p+1. In the second case p_(n+1)=p+1. Equivalently, in every
successful case, with v=sum L_i,

    q=1+(v mod 2),       p_(n+1)=q*p+1.                 (1)

These are necessary and sufficient conditions for the **single-exception
construction**, not necessary conditions for a numerical equality in (1).
A different larger cycle can happen to have the same numerical period.

### Proof

The initial ascent carries the payload one cell ahead of the last
piston. It first reaches position n upon the first visit to height n-1.
A stay at that height exchanges payload positions n-1 and n. A payload
at n stays fixed throughout a lower excursion, and its next returning
rise to height n-1 pulls it back to n-1.

If a maximal-height run is left with the payload joined, its first
fall carries the payload left too. Subsequent falls keep it joined.
Because a fall cannot be followed by a stay, the next nonfalling step
is a rise and is exceptional. Its source is the root exactly when
this is the final strict descent; an earlier descent must turn at a
positive height before reaching the root.

For a nonfinal first maximal run, survival therefore requires odd
length: the payload enters at n and must leave there. Every subsequent
nonfinal run is entered at n-1 and must have even length to leave at n.
The final run, if distinct from the first, must have odd length to
leave joined and reach the root. If it instead has even length, the
payload completes the lower lap at n, then the odd first run of the
second lap leaves it joined too early. Thus no later root-only return
was missed. For a single run, even length reaches the root in the
first lap, and odd length in the second. Before these times every
arrow agrees. Projection forbids an earlier root return. This proves
the criterion and (1).

## 3. The next terminal word, including its phase

Let I be inclusive cumulative parity on finite binary words:

    I(u)_t = u_0 xor ... xor u_t.

For every successful extension the exact root-anchored terminal word is

    w_(n+1) = 0 || I(w^q),                                (2)

where w^q is q consecutive copies, not coordinatewise exponentiation.
The leading zero records the exceptional ordinary step out of the
larger root. At time t after its successor B, the payload is at n
exactly when the number of visits of the base to height n-1 up through
time t is odd. Before the first such visit both quantities vanish;
each positive return to that height swaps the two active payload
positions. The [record-maximum normal form](payload-record-maxima.md)
gives the same identity, including all intervening lower excursions.
This proves (2). It retains exact terminal counts, and hence their
parity for the physical pulse formula.

In polynomial form, over F_2, put W_n(z)=sum_t w_t z^t. Then

    (1+z) W_(n+1)(z)
       = z (1 + (q-1) z^p) W_n(z).                       (3)

There is no boundary remainder: w^q has even total parity. This is a
finite-field antiderivative, with the root fixing the integration
constant. For a chain of d successful extensions,

    (1+z)^d W_(n+d)(z)
       = z^d W_n(z) product_(j=0..d-1)
                         (1 + (q_j-1) z^p_(n+j)).        (4)

The binomial coefficients of (1+z)^d explain the Pascal-triangle
connection. Formula (4) is conditional on each physical extension
criterion; a formal polynomial identity alone does not certify it.

## 4. Two terminal visits give two exact new widths

Suppose n is even and v_n=2. The even-sector theorem makes terminal
ones isolated. By the endpoint times above the whole terminal word is
already determined by n and p. Set d=p-2n+2, an even integer >=2.
Two applications of the criterion give

    p_(n+1)=p+1,        w_(n+1)=0^n 1^d 0^(n-1),
    p_(n+2)=p+2,        w_(n+2)=0^(n+1) (10)^(d/2) 0^(n-1).

In particular v_(n+1)=d and v_(n+2)=d/2. No larger state, sweep, or
orbit is needed once the two-visit premise and p are supplied. Examples
are widths 8,9,10 with periods 30,31,32 and terminal counts 2,16,8;
and widths 16,17,18 with periods 466,467,468 and counts 2,436,218.
The pulse counts in these two triples are respectively 23 and 451.
The theorem explains these plateaus; it does not assume that there
are infinitely many even widths with two terminal visits.

## 5. A word-based bound on extension chains

At even width, the terminal ones of the canonical orbit are isolated:
the alternating native sectors put terminal zero in every other phase.
Thus the single-exception criterion there reduces to v in {1,2}.

At odd width n>=3, a successful extension must have just one positive
run, of even length. Indeed its output has even width and isolated
ones. The derivative of such a word has only even positive-run lengths
(adjacent derivative pairs may merge). By (2), that derivative is
0||w^q. Since w starts and ends in zero at odd width, every run of w
must therefore be even. Of the successful patterns in section 2, only
one even run remains. Conversely that pattern always succeeds.

These facts bound a successful chain explicitly. Start at an even
width n>=4:

* If v=1, the ramp endpoints force p=2n-2. The next odd word has one
  run of length 2n-2; the following even word has n-1>=3 isolated ones.
  There are exactly two successful extensions, then the test fails.
* If v=2, section 4 gives d/2 terminal ones two widths later. If d>=6,
  the test then fails. If d=2, that later even word has v=1, giving
  four successful extensions in total. If d=4, it has v=2 with new
  gap parameter d-2=2, giving six in total.

For an odd starting width, one success produces an even width with
v=L/2. If L>=6 it stops there. L=2 gives at most three successes;
L=4 gives five, because its next even gap parameter is two. Width two
is checked directly: 2->3->4->5->6 gives four successes and then stops.
Therefore no canonical chain has more than six consecutive successful
single-exception extensions. This is an upper bound; no canonical
six-step example is asserted. Apart from the width-two chain, such a
chain can contain at most one doubling in (1).

This closes the proposed indefinite amplifier within this precise
canonical construction. Its positive use is conditional exact period
and history extension. An algorithm crossing further widths must
handle additional changed arrows rather than continue (3) formally.

The [subsequent kernel classification](unimodal-return-kernels.md#7-consequences-for-canonical-histories-and-extension-recursion)
sharpens this bound to an exact all-width list. Among n>=2, one terminal
run occurs only at widths 2,3,4,5,9,17; at even width, one terminal visit
occurs only at 2,4 and two visits only at 8,16. Consequently the successful
source widths are exactly 2,3,4,5,8,9,16,17. The longest chain has four
extensions, from two to six. No source width above seventeen passes.

## 6. Implementation and audit

[canonical_root_extension.py](canonical_root_extension.py) accepts a
supplied acyclic concatenation program for the terminal word. Its run
summary stores the number of positive runs, their odd-count, the first
and last run lengths, endpoint runs and total ones. Concatenation only
merges the two boundary runs. The criterion is therefore a constant
number of summary queries after compilation.

Cumulative parity is a two-state transducer. For each input program
node the implementation compiles its output for each possible incoming
parity. At a concatenation uv, the second child's incoming parity is
the first one's initial parity xor the parity of the ones in u. Shared
children are compiled once. Thus a g-node supplied program takes O(g)
integer operations and O(g) output nodes for one extension. Lengths,
run counts and clocks have O(log p) bits. Explicit input histories still
cost their full read/construction work; authentic canonical input is a
premise, not something the run guard proves. Arbitrary-time bit queries
walk the output program, while explicit expansion requires a stated cap.

Seven tests check all binary words through length ten for the transducer,
all splits through length eight for run-summary composition, genuine
small canonical extensions, two-visit formulas and input limits. The
[independent audit](results/canonical-root-extension.json) additionally
checks:

* All 2,721 abstract ramp walks with maximum height 1--5 and a central
  walk of at most ten steps satisfying the fall/stay restriction. An
  independent payload table verifies the first exceptional source and
  every successful output word: 665 succeed, including 30 double laps;
  2,056 first hit a nonroot exception. This takes 33,026 payload steps.
* Every canonical orbit at widths 2--40, using the independent scalar
  sweep: 1,583,138 sweeps and 56,647,930 gates. All 38 adjacent-width
  criteria agree with an exact count of changed sources. All eight
  successful larger terminal words agree in full. Through width eighteen,
  2,212 direct physical sweeps separately verify the changed-arrow detector.
* Forty-five abstract even-width chain cases verify the two-, four-,
  and six-step branches of the bounded-chain proof. These words are not
  asserted to be canonical examples.
* A synthetic terminal word of length 10^100+466 undergoes two exact
  extensions, with no source or larger sweeps. The output programs have
  460 and 461 nodes; the whole construction creates 2,292 word nodes.
  This tests compressed arithmetic, not a canonical period at that size.

The canonical source-history construction reads 1,561,532 input bits and
creates 324,996 program nodes across the adjacent-width checks; it is
explicitly charged rather than treated as a free history oracle. The
large-word and abstract-walk controls test the theorem's algebra and
guard separately from physical realizability. Five code hashes accompany
the results. Reproduce with:

```sh
python -m unittest test_canonical_root_extension
python canonical_root_extension_audit.py > results/canonical-root-extension.json
```

Keep the exact canonical extension and the binary-integration identity.
An indefinite recursion through just one changed source is now closed;
the next useful continuation must calculate a return through more than
one changed source or exploit another structure inside that return.
