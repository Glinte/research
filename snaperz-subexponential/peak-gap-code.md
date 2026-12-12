# A full binary code for the stopped marker

A finite word u of nonnegative occupancies is called admissible here
when every site is positive somewhere on its finite ordinary orbit.
Include the empty word. Its mass may exceed its width. Such words
are exactly the prefixes strictly before the final occupied site of
[stopped basin](peak-gap-stopped.md) rows. Indeed every prefix surplus
is nonnegative by the first strict deficit test. After appending a
positive site and padding to the total mass, the earlier first visits
are unchanged. Until an initially zero site is first activated, that
event under inverse sweeps depends only on the prefix through that
site. The converse follows by the same test.

There is a bijection from arbitrary finite binary words, modulo
leading zeros, to admissible u. The number of ones is the length
of u. Generation uses the inverse sweep I, beginning at empty.

    bit 1     u <- I(u || 1)
    bit 0     u <- I(u + [last entry positive] e_last)

Use the identity at empty on bit zero. Define c to be the cost of
a code, charging one for each 1 and for each 0 read at a word ending
in a positive entry. It equals the final mass. In particular every
code of length t has cost at most t.

## Proof and counts

A stopped marker just after u evolves its earlier prefix by sweeping
u, then using the following rule on the resulting last entry.

* Zero is unchanged.
* One is removed, shortening the word by one.
* An entry at least two is decreased by one.

The corresponding bit is one exactly when the word shortens. These
are just the two possible outcomes of the last gate into the
positive marker site. Thus the rule reaches empty precisely on
admissible words by the basin theorem. In reverse it has exactly
the two preimages above. In particular for the nonshortening case
a positive last entry forces the restoration of one unit, and a
zero forces no restoration. Starting with an arbitrary word and
appending a marker can use a longer ambient width if necessary.
A permanently empty site would prevent the marker from reaching
zero, so every generated prefix really is admissible.

Write sigma(u) for the time to empty. Reading the bits in reverse
order returns the unique code without leading zeros. Its length
is sigma. Consequently

    # { u of length j : sigma(u)<=t } = binom(t,j),
    sum_u z^sigma(u) x^length(u) = 1 + zx / (1-z(1+x)).

At fixed Catalan width n take precisely the codes with c<n and
complete each decoded u by one pile of size n-c and trailing zeros.
These are exactly the S_n basin rows. Their last position is the
number of ones and their stopped time T is the code length. Every
code of length t<=n-1 is available. The t-ball in the stopped tree
therefore contains exactly 2^t rows, of which binom(t,j) have
last site j.

The difference S_(n+1)-S_n counts codes of cost exactly n. Among
these codes, those with n ones count exactly the E_n erodible rows.
In this balanced case each zero bit is free, recovering the
[deletion code](deletion-code-counting.md) in reverse chronological
order. More generally the reciprocal permanent-zero probability of
[geometric renewal](peak-gap-renewal.md) is exactly the sum of

    q^cost (1-q)^ones

over normalized codes, including empty. Indeed this is the sum of
probabilities of surviving prefixes of every length, hence the mean
stopping length.

## Reflection of the initial tree

Let a normalized code of length t<=n-1 be given. Its row under the
contact reflection K has initial pile n-t and a positive tail
composition of t, then zeros. Read the code from the start to
produce that composition, starting a part of size one for each
one bit and increasing the last part for each zero. This identifies
the initial tree with the [composition family](mass-prefix-obstruction.md).

Indeed Q=K P K is the [reverse stopped sweep](peak-gap-tree.md).
On these positive rows it adds one to the head and removes one
from the last tail part, dropping a zero part. K preserves the
last position. Hence the preimage increasing that position reads
bit one and the preimage preserving it reads bit zero. Induction
from the root proves the formula. When the tail is empty its
nonincreasing preimage is the root.

## Ordinary sweeps directly on codes

At a fixed width n write D(v) for decoding, C(u) for normalized
encoding. P deletes the final bit. The ordinary A has this rule.

1. Delete the final bit of the current code, treating empty as
   having an implicit final zero. Call the shortened code v.
2. If the bit was one, or c(v)=n-1, return v.
3. Otherwise return C(D(v) || (n-1-c(v))).

A shortening of the earlier prefix is a fall of the last particle,
so P and A then agree. Otherwise their only difference is the
last gate from the stopped pile into a zero. This moves one
particle exactly when the stopped pile has at least two units,
which gives step 3.

For the inverse I applied to code u with decoded word w the rule is

* If c(u)<n-1, append a one.
* At equality, if w ends in zero append a zero.
* Otherwise delete the last entry of w, reencode, and append a
  zero, normalizing leading zeros.

Use the identity at width one. The first case undoes an ordinary
fall, and the second undoes a stay. In the last case the current
row has final gap one. Fold that singleton onto the preceding pile,
then take the nonshortening preimage under P. This is precisely
the preimage of the unfolded row under A.

The routines in [peak_gap_code.py](peak_gap_code.py) use literal
sweeps for conversion. The code length can exceed the physical
width, and these rules do not yet bound the cost of a long ordinary
orbit. Run `python -m unittest peak_gap_code_test` for all binary
words through length ten and all Catalan rows through width nine.
