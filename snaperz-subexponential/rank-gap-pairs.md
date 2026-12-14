# Two gap observations of one particle gate

The [counters](rank_gap_pairs.py) predict two streams for each
gate. On the packed lap these streams are reflections of one another.
Only one pair of symbols can pass all the natural equality checks
and still violate the gate. There are two ways to exclude that pair.

* With the unmodified streams the work is \(\operatorname{poly}(n,D,L)\),
  where D measures the individual streams and L measures ambiguity
  on repetitions of a shared projection.
* Adding **one bit** to just the reflected stream removes L entirely.
  The work is \(\operatorname{poly}(n,G)\) where G measures each
  enlarged reflected stream on its own.

Both counters take only n and return the period, midpoint bit and
physical pulse count. No subexponential growth bound for G or for
both D and L is known. The extra bit is charged jointly with its
reflected stream, even though it can be computed on the opposite
stream with just two successive symbols.

    from rank_gap_pairs import GapPairs, Guarded
    for counter in (GapPairs(), Guarded()):
        print(counter.packed(19), counter.work)

## A gate with two views

Write \(P_j(t)\) for the zero-based site of particle j on the
ordinary packed lap, with ranks starting at one. Use the fixed
boundaries \(P_1=0\) and \(P_{n+1}=n+1\). This places the sentinel
one site farther out than in the [particle sweep](facilitated-sweep.md),
leaving the last gate unchanged since the right gap stays positive.
Write
\[
  z_i(t)=P_{i+1}(t)-P_i(t),\qquad
  a_i(t)=P_{i+1}(t-1)-P_i(t).
\]
At step t gate i updates particle \(i+1\) for \(1\le i<n\)
in increasing order. Its inputs and outputs are
\[
  (a,b)=(a_i(t),z_{i+1}(t-1)),\qquad
  (c,d)=(z_i(t),a_{i+1}(t)).
\]
It exchanges \((0,b)\) and \((1,b-1)\) for positive b and
fixes every other input. Our two observations are
\[
                      X_i=(c,b),\qquad Y_i=(a,d).
\]
By [particle reflection](family-reversal.md) on the packed lap,
\(P_j(t)=P_j(n-j-t)\) modulo the period p. Substitution gives
\[
                       Y_i(t)=X_i(n-i-t).
\]
The fixed sentinel also satisfies this identity.

Take D to be the maximum of one and the number of distinct
length-k substrings divided by k over individual X words on
\(1\le t<p\) and all positive k. Use ordinary substrings.
For a reflected word the same ratio is at most \(D+1\). Indeed
all factors missing from the reversed X word must cross the one
omitted phase of the full cyclic word, at most k starts.

## A single forbidden coincidence

The table gives all compatible pairs. Neither stream ever has
letter \((1,0)\), so a proposed copy cannot contain it.

| X | Y |
|---|---|
| \((c,b)\), \(c\ge2\) | \((c,b)\) |
| \((1,b)\), \(b\ge2\) | \((0,b-1)\) |
| \((0,b)\), \(b\ge1\) | \((1,b+1)\) |
| \((1,1)\) | \((0,0)\) |
| \((0,0)\) | \((0,0)\) or \((1,1)\) |

Give each X symbol its own key S except that \((1,1)\) takes
key \((0,0)\). Give each Y symbol its partner's key, well
defined by the table. Mark \(A=[X=(1,1)]\) and \(B=[Y=(1,1)]\).
Equality of keys and absence of a simultaneous A and B are
equivalent to the gate. A moves the particle right into the old
site of its follower. B moves it left from a tie with its follower.

For the first counter join times t and u on each gate when the
S neighborhoods of radius \(L|t-u|\) occur in full and are equal.
Take the least positive integer L such that no component at any
gate has both marks. The [alignment test](rank-alignment.md) and
[adaptive bisection](rank-separation.md#a-conservative-check-inside-an-exact-one)
check the condition on copies without constructing any of these
graphs. In particular every proposal failing the preliminary
equality tests below is rejected first. The proof of the bound
on adaptive doubling then applies, since any interval which fails
the alignment test but passes both halves in order belongs to a
genuine prefix.

## A bit that avoids the alignment search

For the second counter append to Y the bit
\[
           E_i(t)=[z_i(t-1)=1\ \text{or}\ z_i(t)=1].
\]
Define G as for D using just the individual \((Y_i,E_i)\) words.
Forgetting E and applying reflection back gives \(D\le G+1\).

**Lemma.** On a genuine trajectory \(B(t)=1\) implies
\(E_i(t+1)=0\), whereas \(A(t)=1\) implies \(E_i(t+1)=1\).

Indeed B puts \(z_i(t)=0\) and \(a_{i+1}(t)=1\).
The next gate therefore puts \(z_{i+1}(t)=0\). There is always
a next gate in this case since the sentinel gap is at least two.
At the next tick the follower is tied on the input. The gap
\(a_i(t+1)\) is zero or one by unit speed and ordering, so
\(z_i(t+1)=0\) in either case. For A the first output gap
already equals one.

On an offered interval the first bit is checked literally.
Compare all later bits with the projection on consecutive X
letters. On consecutive enlarged Y letters separately, reject
any B followed by a set bit. At the final tick of the interval
check for simultaneous marks literally. With the key comparison
these tests are exact. A collision anywhere before the final
tick would force the following bit to be both zero and one.
The lemma ensures that genuine intervals pass, including intervals
of length one. This uses only equality and projections of one
or two consecutive letters inside a single grammar.

**Why the bit can cost something.** Take a gate near the middle
of a large packed row. During ticks \(1,\ldots,n-1\) the last t
particles have advanced to sites \(1,\ldots,t\) in order, and
all earlier particles are at zero. Then \(Y_i=(0,0)\) throughout
at any internal gate \(i\le n-2\). But \(X_i\) changes from
\((0,0)\) to \((1,1)\) at \(t=n-i\), as does E from zero to one.
No fixed radius of Y determines E. This example does not give a
large substring ratio.

In fact no fixed-radius functions of the two separate windows
can identify compatibility by equality of their outputs at the
center alone. The ramp gives arbitrarily long constant windows
with \((X,Y)=(00,00),(11,00)\) at the same gate, using two
digits per pair. Reflection gives \((00,11)\) as well.
Transitivity would accept \((11,11)\). This argument concerns
an equality test on unaugmented windows without a time label.

## Continuity and construction

Both counters predict the streams separately on the nonreturning
ticks. Compare the first proposed letters with one literal sweep.
The following further equalities suffice for continuity.

1. Equate \(a_{i+1}(t)\) on consecutive Y streams. At the left
   boundary \(a_1(t)=z_1(t-1)\).
2. Equate the second coordinate of \(X_i(t+1)\) with the first
   of \(X_{i+1}(t)\) wherever both exist. At the last gate
   use \(a_n(t)=z_n(t)\) from the last Y instead.

With the chosen gate test this gives the true interval by induction
on time and then on gates. Prefix sums of the final output gaps
recover the row. The last Y stream would need second coordinate
\(n+1\) at a packed return, impossible in any copy. Count the
first literal return, and at even p read this coordinate at
\(p/2\), testing for two. Width one returns immediately.

The [copy predictors](local-history.md) and
[prefix search](level-history.md#finding-the-records) give
polynomially many rounds and polynomial grammar sizes in n and
the maximum individual ratio. Every test above costs polynomial
work in those sizes and, only for the first version, L. This
includes finding the streams from n alone. The coincidence graphs
and reflections are used only to bound the work.

## Checks and measurements

The [census](rank_alignment_census.cpp) uses the same component
algorithm as for [position pairs](rank-alignment-census.md).
The last gate needs no check because neither mark occurs there.
The rank shown is the particle being updated. The positions of
the two marks are representatives from a component at scale
\(L-1\), and need not be adjacent.

| n | p | Rank | L | A time | B time |
|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 11 | 59 | 238 | 234 |
| 28 | 7520 | 19 | 453 | 5172 | 5170 |
| 31 | 115318 | 18 | 1909 | 60026 | 60021 |
| 37 | 386156 | 35 | 9147 | 372175 | 372178 |
| 43 | 2232314 | 39 | 10120 | 1546987 | 1546988 |
| 50 | 439822 | 47 | 28365 | 338299 | 338297 |
| 56 | 926640 | 49 | 35627 | 565712 | 565708 |
| 69 | 1125011 | 47 | 28365 | 1023488 | 1023486 |

In every listed row the last edge that first mixes the marks
as the scale decreases has shift one. The gap key can thus lose
a great deal of information even on nearby times. L bounds a
worst case in the proof. A run need never try that scale on
the actual copies. At width 19 the unmodified counter copied
316 ticks and the guarded one copied 310, out of 935 before
the return.

    g++ -O3 -std=c++17 rank_alignment_census.cpp -o /tmp/gap-census
    /tmp/gap-census --gaps 16 28 31 37 43 50 56 69
    python3 -m unittest rank_gap_pairs_tests test_rank_alignment_census

The [tests](rank_gap_pairs_tests.py) check the table, reflection,
the bit implication, perturbed proposals, the counts and the
census against explicit graphs on small laps.
