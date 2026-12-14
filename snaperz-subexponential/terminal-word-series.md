# Counting a prescribed atom word at every width

Let w be any nonempty word of directed N atoms. An occurrence is
a marked starting row whose next |w| forward turns have precisely
those atoms, in that order. Continue through a possible return
to the start. Count each starting row just once. The empty
exterior and the two copies of marks are as in the
[independent tests](terminal-word.md).

Write C=1+z C² for the Catalan series and a for the width of
the first atom. There is an effective formula

    sum_n (# occurrences at width n) z^n = z^a C Q(z) R(z,C).

Q is an integer polynomial of degree at most the left window L.
R is a nonnegative integer polynomial. For an internal first
letter of deficit h its z degree is at most the right window M
and its C degree at most h+M+1. For an external first letter
R is zero or one.

After construction the count for a given n takes polynomial time
in n and the formula size. Construction costs singly exponential
work in the window lengths and initial deficit, times a polynomial
in the explicit word description. It does not depend on n. This
is a formula for the **whole ensemble**. It does not select which
marks are on the packed lap.

[Compiler](terminal_word_series.py) · [Tests](test_terminal_word_series.py)

## Example

Let α be the top vertex with empty z and code (1,1). Its step
takes three ticks, its left deadline is five and its N edge is a
loop. For two consecutive copies the result is

    z^4 C (1−z−z²−2z³−2z⁴−6z⁵−2z⁶−2z⁷) (1+z C).

The left condition is eight silent outputs. The raw right input
y is Catalan. The [push and read test](terminal-word.md#positive-sweeps-on-the-right)
requires that after prepending zero, injecting once and sweeping,
then sweeping again, the head is one. On nonempty y this is
equivalent to y starting with a singleton. The empty y also
passes, giving 1+z C.

    from terminal_component import Vertex
    from terminal_turns import Turn
    from terminal_word_series import series
    alpha = Vertex(False, Turn((), (1, 1)))
    data = series([alpha, alpha])
    print([data.count(n) for n in range(4, 12)])
    # [1, 1, 1, 2, 8, 28, 110, 404]

Two letters can already have several smallest realizations.
For example choose the top atoms with empty z and codes
(2,0,2,0) followed by (2,0,3,0,0). At minimum width nine there
are three distinct possibilities for the raw right word,
(2,1,0,0), (1,1,1,0) and (0,1,2,0).

The left side can be ambiguous too. Take seven copies of the
empty-code top atom with empty z, then the empty-code top atom
with z=(3,1,1,0,0). The left location only decreases by five
in total. Yet the smallest possible left word has width ten,
with three choices. Thus a single N move has a unique atom,
but a word of prescribed atoms need not have a unique
smallest realizing passage.

## Left factor and the cancellation

Let c_p count the accepted left inputs of width p. Use H,L
from the [left window](terminal-word.md#the-left-test-sees-a-short-suffix-in-a-later-phase).
The claim is

    sum_p c_p z^p = C Q(z),        deg Q ≤ L.

Here is a direct proof of the cancellation using the
[permanent-separator law](terminal-boltzmann-law.md#2-last-exits-produce-independent-catalan-blocks).
For 0<z<1/4 sample a sequence of independent Catalan words,
each specified word of width p having probability z^p/C.
Place them from right to left with one separating zero between
consecutive words. The rightmost word is the free advanced
phase A^H X. This has the same law as X by bijectivity.

By the window lemma the event depends only on the last L
sites. This includes the case when the rightmost word has
width less than L. In that case the longest balanced suffix
of the L sites is exactly the rightmost word. The probability
of any given parked suffix of length L and deficit j is

    z^(L−j) sum_i (−z)^i binom(j+1−i,i),

by the [finite suffix weights](terminal-boltzmann-law.md#3-every-suffix-weight-is-a-polynomial).
It is a polynomial of degree at most L. Summing over the
accepted suffixes gives Q. The same probability from the
rightmost word alone is the left series divided by C.
The identity on the interval implies the formal identity.

In particular it suffices to compute c_0 through c_L and
multiply by 1/C=1−z C, truncating after degree L. No larger
widths need be examined.

## Right factor and the last shared particle

An external start has only the empty right input. For an internal
start let h be its deficit. Parked words of deficit h and mass e
have length h+e. Write their particle positions as a nondecreasing
list p_i, ranks from one and sites from zero. The parking condition
is precisely

    0 ≤ p_i ≤ h+i−1.

Their series by mass is C^(h+1) by splitting into Catalan factors
at the h separating zeros. If M=0 all such words are allowed.
Otherwise enumerate e=0,...,M and run the test at each row.

* A success at e<M contributes z^e.
* A success at e=M with last particle at s contributes

      z^M C^(h+M−s+1).

Indeed the test is constant on all extensions agreeing on the
first M particle positions. After subtracting s from the
remaining positions, they satisfy exactly the parking inequalities
with deficit h+M−s. This includes the extension of zero mass.
The cases are disjoint and exhaustive. Their sum gives R.

## Extraction and checks

The two factors multiply because the left and right tests are
independent and the width is a+p+e. For positive k use

    [z^j] C^k = k binom(2j+k,j) / (2j+k).

The compiler can also accept a width cap. It then uses no exterior
larger than cap−a and reports only coefficients through the cap.

Run `python3 -m unittest test_terminal_word test_terminal_word_series`.
The tests compare every realized pair through width eight,
check both window bounds against longer inputs, and verify
the displayed example also at width 1,000.
