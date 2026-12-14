# A word of atoms has two independent tests

Follow the [marked forward returns](terminal-passage.md), recording
the directed [atom](terminal-atoms.md) of each N move. Omit the
locations. Fix **any nonempty finite word** of these atoms.

The set of its occurrences across all widths is a Cartesian
product. One may take the left part of any occurrence and the
right part of any other occurrence. The result realizes the
same word, possibly at a different width. Both tests are
deterministic, use only forward sweeps on the changing words,
and have bounded dependence on their initial conditions. In
particular, **every** fixed word admits an
[all-width counting formula](terminal-word-series.md).

This describes all marked starts. The packed orbit need not
contain the recombined start. Even on that orbit a single atom
does not determine its successor.

[Verifier](terminal_word.py) · [Tests](test_terminal_word.py)

## What a letter keeps

At the atom α write its turn as (z,c), let ℓ be the lower bit
and a the head, or zero. At an internal read c=(a,B,0^h), where
the h zeros constitute the unused word. At an external read
use B=c[1:] and a special symbol for h. An occurrence has

    left field    X || z
    code          (a,B,Y)     if nonempty, else empty.

X is Catalan. Y is parked of deficit h, or empty at an external
read. We use the raw coordinate y=K Y. It has exactly the same
range as Y. The width is

    size(α) + |X| + mass(y).

For the letter precompute δ=Nα and τ=Fδ. Let Z be the z field
of τ, r the elapsed forward time and λ the left deadline, so

    λ = r + f(δ),       f(δ) = |Z| + head(δ) + 1.

Test the left word for absence of a terminal one at times
1 through λ. By the atom theorem this and the initial parked
condition are precisely the requirements for a single letter.
The time and terminal visits of the step are the same as for α
alone. A left extension keeps both code lengths fixed and a right
extension increases them equally at an internal edge.

## Two equations for a transition

Suppose the next letter is β. Match the copy bit and head of
δ and β. Write zβ for the left field of β and Bδ, Bβ for the
two digit lists. The new exteriors X',Y' satisfy

    X' || zβ = A^r X || Z,                                  (1)
    Bβ || Y' = ρ(Bδ || ρ Y).                                (2)

The output must have the prescribed suffix in (1), the prescribed
prefix in (2), and the right type at β. Each side gives at most
one answer. The left answer is automatically Catalan because
the whole row and removed suffix are both balanced Catalan words.

Indeed the left extension at N is E A^λ X. The one at F then
gives E A^f(δ) E A^λ X = A^r X. The separate right action at N
is ρ Y and F reflects the whole word after the head by ρ. These
are exactly (1) and (2), including empty lists at an empty code.
The next single-letter test confirms that β is the actual atom
there. Conversely every occurrence gives these tests and equations
by uniqueness of factorization. Iterating proves the Cartesian
product assertion.

In particular the location increments are fixed by the letters,

    |X'| − |X| = |Z| − |zβ|,
    mass(y') − mass(y) = mass(Bδ) − mass(Bβ).

An entire location list can be recovered from one starting
location. The packed starting atom has empty exteriors.

## Positive sweeps on the right

Operate directly on y=K Y. The [reflection scan](terminal-lifts.md#a-forward-construction-and-a-sharp-splitting-test)
uses W=A D K, ρ=U W, so W(ρ Y)=K Y. Equation (2) becomes
the following two instructions.

* For b in Bδ from right to left prepend a zero, then b times
  increment the head and sweep. Sweep once more.
* For b in Bβ from left to right require the current head to
  equal b. Remove it and sweep what remains.

The result is y'=K Y'. A sweep of empty is allowed. At an
external β require y' empty. Otherwise the deficit test follows
also from parkedness of the entire reflected tail and the
digits already removed.

For the whole word put

    M = sum over transitions (|Bδ| + |Bβ| + mass(Bβ)).

If M>0, agreement on the first M particle positions of y suffices
for the same outcome, including success or failure. A shorter
list is read in full. At M=0 a single internal letter accepts
every right word of its type. If the starting letter is external
there is just one possible right input.

For the proof use the [ordered particles](facilitated-sweep.md)
of a nonnegative row. Trailing zero padding does not affect a
sweep when the output fits. Two rows agreeing on their first m
particles agree on at least their first m−1 after a sweep since
the last shared rank alone can depend on the next particle.
For the temporary rows in the scan, a site at the right boundary
cannot spoil this assertion. In the shorter row the shared
nonfinal ranks cannot move beyond that boundary, being blocked
by the next shared particle if tied there. All earlier motions
have the same rule with or without a terminal gate.

A prepended zero shifts the agreed positions uniformly. An
injection adds one agreed particle before its sweep. The extra
sweep of a push thus costs one rank in total. Reading b particles
costs b+1, enough to verify the exact head and then sweep.
The sum is M. A test of emptiness at an external destination
cannot distinguish two such inputs either. Each still has
positive mass since M exceeds the total required removals when
M>0. This proves the right bound. The case M=0 with an internal
start must be a single letter, since an internal δ has nonempty
Bδ.

## The left test sees a short suffix in a later phase

For letter i put s_i equal to the sum of earlier r values and
d_i equal to the sum of earlier left location increments.
Both start at zero. Define

    H = max_i (s_i + λ_i),
    b = max_i (−d_i − s_i),
    L = H + b.

For a left input X of width p≥L, the entire test depends only
on the final L sites of A^H X. Here the power is on the free
starting row, without any suffix operations. In fact if this
suffix is u and its longest balanced suffix is v, the outcome
is the same as on X₀=I^H v. The empty v is allowed.

To prove the first statement compare the actual left calculation
with the free trajectory x(t)=A^t X. At time t we know the last
b+t sites of x(t) by the [inverse cone](terminal-window-counts.md#1-the-finite-inverse-cone).
We maintain the following facts on every surviving branch.

1. The current row agrees with the free one through site
   j=p−b−t, using one-based sites.
2. Its entire part after j is known, including its length
   b+t+d_i at the start of letter i.

The extra tests for a letter may use a separate branch after
its r sweeps, up to time s_i+λ_i. At a tick t<H we have j≥1.
The effective pile at j just before the outgoing gate equals

    mass(x(t+1)[j through p]) − mass(x(t)[j+1 through p]).

Both terms are known and the effective pile is common because
the prefixes agree. Sweep from it through the known part.
This recovers the new suffix starting at j and leaves agreement
through j−1. It also reveals the new terminal bit. At a transition
the replacement in (1) only touches the known part. Indeed the
new known length b+s_(i+1)+d_(i+1) is nonnegative, so the tested
suffix cannot extend into the unknown prefix.

The same argument permits replacement of A^H X by the parked
word u itself. Mass balance was only used as a difference of
suffix masses and works for any total mass. The parked word
splits at permanent separating zeros into Catalan factors,
the last being v. At the initial time these factors have been
advanced by I^H. All the tests and updates ignore the preceding
factors. In particular a required balanced suffix in (1) cannot
cross a separator. Any suffix including it has strict mass
deficit. When the last factor is empty its terminal test agrees
with the separating zero. This proves the stronger statement.

## Checks

Run `python3 -m unittest test_terminal_word test_terminal_word_series`.
The tests compare both exterior outputs against literal
factorization through width nine, recombine exteriors from
different starts, and check wrong continuations. They also
compare the two bounded-window tests with longer inputs.
