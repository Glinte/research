# A uniform ceiling for positive boundary programs

**The existing primitive compiler admits at most three successive
one-coordinate inductions of any positive operator word containing E.**
This holds regardless of word length or the magnitudes of its binary
encoded A/P powers. Searching longer positive words cannot remove this
compiler's obstruction. The bound is attained by the canonical seed E,P.

This is a theorem about the particular rewrite rules in
[boundary-word induction](boundary-word-induction.md), not about every
possible identity between positive words. Whole-word identities that pass
through tower interiors, signed programs, and different coordinates are
outside its scope. It is not a lower bound for the original pulse count.

## Setup

Words below are in execution order. A positive word has positive integer
A/P exponents and E instructions of exponent +1. Zero powers may first
be removed. Adjacent A/P powers are merged; no cancellation is possible.
Let I(W) be the current compiler's first return to B: compile W from B,
then compile it from C as well if its first pass ends on C. A failed
primitive obligation means I(W) is undefined. The induction depth is
the number of consecutive successful applications before that failure.

The positive rules are

```
P^q on B -> P^q on B       P^q on C -> A^q on C
E   on B -> P,E on C       E   on C -> P on B
                           A   on C -> P on B.
```

No positive A power is accepted from B, and only A^1 is accepted from C.
Thus, before its first E, any compilable word consists only of a P power.
The first E survives in the lower word, and positivity prevents its
deletion or cancellation of any subsequent obstruction.

We also allow the optional normalization that moves a leading P power
to the end before each induction. This is a conjugacy by that tail power:
it fixes the root and preserves the full-word signed clock, since the
two conjugating constant clocks cancel. The proof below covers this
normalization too.

## Proof

**Single exchange.** Directly applying both boundary passes gives

```
I(P^r E P^s) = P^(r+1) E A^(r+s) P^(s+1),    r,s >= 0.
```

Writing d=r+s, the depth is one if d>=2, two if d=0, and three if d=1.
For d=0 the next word has a single E and total P exponent two. For d=1
the second induction gives P^(r+2) E P^(s+2), whose total P exponent is
five; its next induction produces an unsupported A^5. Moving a leading
P power to the end does not change these totals.

**An E followed by A.** Any word with prefix P^r E A has depth at most
two. If its first compilation succeeds, it has the form

```
P^r E A P^s U,
```

where U is empty or starts with E: another A would be attempted from B.
If U is empty, its first lower word is P^(r+1) E P^(s+1). The total P
exponent is at least two, so the preceding calculation gives exactly
one further induction. If U starts with E, the first lower word begins

```
P^(r+1) E P^(s+2) E ... .
```

Any next successful induction therefore begins with P^(r+2) E A^(s+2).
The following attempt fails at this A power. Failure elsewhere can only
reduce the depth. Rotating the leading P block preserves this internal
obstruction.

**Two consecutive exchanges.** A word with prefix P^r E E similarly has
depth at most two. After those exchanges it is back on B, so it must
continue with P^s and then either end or begin another E, if it compiles.
Its lower word is respectively P^(r+1) E P^(s+1), or has prefix
P^(r+1) E P^(s+2) E. These are the two cases just handled.

**All words.** A compilable positive word containing E can now be written

```
P^r E P^q V,
```

where V is empty or starts with A or E. If V is empty, use the single
exchange calculation. Otherwise:

* q>=2: the lower word starts P^(r+1) E A^q, so no second induction works.
* q=1: the lower word starts P^(r+1) E A. The E,A lemma allows at most
  two further inductions, for at most three in total.
* q=0: the source has prefix E,A or E,E after its leading P block.
  Those lemmas allow at most two inductions. An A power greater than one
  already fails on the first attempt.

These cases exhaust the positive words. Leading-tail normalization does
not change an internal A obstruction or the E,A / E,E prefix following
the first E. In the single-exchange cases only the invariant sum of the
two external P exponents matters. Hence the same ceiling holds when
normalization is applied at any of the induction levels.

Words without E either consist only of P powers, which fix the canonical
root, or encounter their first A from B and fail immediately.

## Consequence for the current counting method

If an input word acts on dimension m, these rules leave residual
dimension at least m-3. A method that then constructs the complete
Catalan residual table therefore needs at least C_(m-3) entries for
m>=4. This is exponential in m even if the source word itself depends
on m. The canonical one-zero seed starts at m=n-1, leaving at least
C_(n-4) entries. A fixed larger initial section changes only the constant
offset if its remaining program is positive.

This statement concerns the explicit full residual table used by the
current method. It does not assume exponential canonical periods and
does not exclude an implicit residual counter, an efficient constructor
of a growing initial section, or a richer induction rule.

## What this changes for learning

The [symbolic audit](boundary_depth_audit.py) checks all 28,501 positive
unit-letter words of lengths one through nine that contain E. Both with
and without tail normalization, it obtains:

| Successful inductions | Words |
| ---: | ---: |
| 0 | 25,622 |
| 1 | 1,798 |
| 2 | 933 |
| 3 | 148 |

This finite enumeration checks the implementation; the prefix argument
above proves the all-word result, including unbounded powers.

Signed words do escape the ceiling. With tail normalization, the words

```
P, E^-1, E^-1             depth 4
P^3, E^-1, P^-1, E^-1    depth 5
```

give exact symbolic reductions. They are not certified physical return
seeds. More decisively, the previously proved lift obeys

```
I(L(W)) = W, with one source step,
L(W)(B(y)) = B(W(y)), with the same signed clock.
```

Thus L^k(A) has depth k, but every source-step factor is one and its
remaining problem is still A. Its root period is exactly the original
period at width m-k. Increasing the depth this way adds coordinates to
an embedded problem; it does not accelerate a fixed original instance.
The audit verifies this control through k=10. The identity proves it for
all k; it was already established in the boundary-word work.

A learning objective should therefore require a certified canonical
seed at the width being counted, preserve both endpoint and physical
clock, and charge construction and evaluation. Reduction depth alone is
insufficient. The next useful proposals are new identities that cross
tower interiors and compose with controlled size, or signed rules
provably equivalent to the actual canonical return. This theorem removes
the incentive to search a larger positive vocabulary under unchanged
primitive rules. It does not establish that signed words will solve the
counting problem, and supplies no new canonical subexponential algorithm.

## Reproduction

```sh
python boundary_depth_audit.py results/boundary-depth-ceiling.json
python -m unittest test_boundary_depth test_boundary_word_induction -v
```

The tests additionally check the single-exchange formula at exponents
up to 10^100, the signed examples, budget exhaustion, and the weighted
tail-conjugacy identity on the complete width-five domain. No physical
orbit data or machine-learning package is required for this audit.
