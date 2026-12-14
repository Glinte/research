# How many bits does a site history need?

On the inverse packed lap take times \(0,\ldots,p-1\). At each
site let \(L,S,U\) be the left, own and right support, with zero
outside the row. The [support counter](support-mirror.md) takes
polynomial time in n and the largest factor ratio of the individual
words \(W=(S,U,LS)\). A factor ratio is the maximum of one and
the number of distinct length-k substrings divided by k over
positive k. Adding the root introduces at most one new substring
per length.

* At every width a four-letter observation of the pile alone
  suffices for this bound.
* At even widths a three-letter observation suffices. A binary
  code of exactly p bits per site has factor ratio equivalent
  to that of W up to absolute constants.
* At every width the pair \(P=(S,U)\) takes exactly p bits when
  \(p\ge43\). The [pair counter](support_pairs.py) also uses a
  separate binary word of at most p bits for each receiving site.
  The [product test](support-product.md) can omit this list at
  a cost depending on its comparison scale.

The counting algorithms construct their own predictions from n.
The codes below give sufficient conditions for small work. A bound
on bits per tick leaves the growth of the factor ratios open.

## One pile

Let \(x_t\) be the pile. Record \(y_t=x_t\) for 0 and 1, and
\(y_t=2+(x_t\bmod 2)\) otherwise. Start with \(U_0=0\). For
\(0<t<p\) the [right-bit rule](local-history-measure.md#how-much-information-does-the-pair-add)
uses only comparisons preserved by this code. With \(a,y,z\)
the preceding, current and next letters, wrapping at the end,

    if y > 0 and (y,z) != (1,1)     U_t = [z >= 2]
    otherwise                      U_t = [a >= 2] OR U_(t-1).

At a positive pile, \(x_{t+1}=1-L_t+x_t U_t\), so
\(L_t=(1+yU_t-z)\bmod 2\). At zero the third field is zero.
Thus a length-\((k+1)\) factor and the first right bit determine
k letters of W. There is at most one further start without this
extension. This bounds the factor ratio of W by a constant times
that of the four-letter word.

## Two ticks at even width

Use the [alternating sectors](local-score-obstruction.md#1-a-cube-with-exactly-one-canonical-vertex).
At site i call \(i+t\) even a right tick and \(i+t\) odd a left
tick. The unpaired even head counts as a right member with an
empty left neighbor. The unpaired empty terminal counts as a
left member. The sectors alternate and p is even.

On right ticks distinguish zero, positive even and odd. On left
ticks distinguish zero, one and larger. Group a right tick and
the following left tick into one token. At odd i the last token
ends at the root.

| Token | Right pile | L on right tick | U on right tick | Following left pile |
|---|---|---:|---:|---|
| Z | zero | 0 | either | zero |
| E0 | positive even | 0 | 0 | one |
| E1 | positive even | 0 | 1 | larger |
| O0 | odd | 1 | 0 | zero |
| O1 | odd | 1 | 1 | odd |

These rows follow from the inverse update and the allowed pairs
\((0,2a),(2a+1,2b+1)\). A positive left member is odd and has
\(U=1\). Its next pile is positive, odd exactly when \(L=1\).
Thus the next token supplies L there. At zeros fill U backwards
using \(U_t=U_{t+1}\) whenever \(S_t=0\), starting with zero at
the returning root. This reconstructs W.

Neither E token can precede Z. After O1 the positive left
neighbor persists because the center stays occupied, so the
next token must be O0 or O1. O1 cannot be last. At odd i it
would give a positive center at the root. At even i the next
right tick is the root, whose pile is zero or even.

Scan greedily, replacing each encountered O1 and its successor.

    O1 O0  ->  E0 Z
    O1 O1  ->  E1 Z

Each replacement starts with E and ends in Z, so no new E Z
can straddle a replacement boundary. Reverse these substitutions
by a one-token lookaround. Encode Z, E0, E1, O0 as 00, 01, 10,
11 in order.

In either direction a length-k output factor needs at most
\(k+O(1)\) input letters and an alignment bit. Encoding may
also need one bit saying whether the preceding O1 consumed the
first token. Backwards filling needs the final U bit. The same
argument bounds the binary ratio from the three-letter input.
Starts within a constant margin of either end, or crossing the
rotation at odd i, cost at most \(O(k)\) extra factors. This
proves the stated comparisons. See the [encoder](support_alphabet.py)
and [tests](test_support_alphabet.py).

## Adjacent supports at all widths

For any inverse Catalan trajectory, the number of possible
length-k pair words over **all** widths and positions is at most
\(C\,1.927^k\) for an absolute C. Reversing time gives the same
bound for ordinary sweeps.

Take sites \(i-3,\ldots,i+2\), padding by exterior zeros.
Padding is consistent because the last pile is at most one.
Cap the six piles at \(6,5,4,3,2,1\), respectively. Each of the
four inner updates is exact after clipping. A positive pile
resets to \(1-L\) when U vanishes and otherwise cannot decrease.
A zero takes the preceding pile minus one, floored at zero,
and the preceding cap is one higher.

For the leftmost positive pile allow either exterior left bit.
For a leftmost zero allow any next value up to six. For the
rightmost positive pile allow either exterior right bit, and
update a rightmost zero exactly. This includes every actual
transition and can admit additional ones. Label each row by
\(S+2U\) at offsets 3 and 4, counting from zero.

The [enumeration](support_language.py) starts with all 5,040
rows. For each label, take the union of successors of rows
with that label and discard empty sets. There are 3,167
reachable nonempty sets. With all sets accepting, define
\(v_j(0)=1\) and sum \(v_{j'}(k)\) over outgoing labels from
j to obtain \(v_j(k+1)\). Determinism by label counts distinct
words. The [integer checks](test_support_language.py) give

\[
  1000 v_j(59)<1927 v_j(58)\quad\text{for every }j,\qquad
  v_0(43)=8\,731\,346\,473\,892<2^{43}.
\]

The recurrence has nonnegative coefficients, so the first
inequality propagates and gives the exponential estimate.
The start count exceeds \(2^{42}\) at length 42. For every
length 43 through 85 it is below the corresponding power of
two. Partition into 43-tick blocks, absorbing any short tail
into the last block. Write each lexicographic rank in as many
bits as there were ticks, least significant bit first. For a
whole word shorter than 43 use the raw pair bits.

Block alignment and bounded padding suffice to translate
factors in either direction. Factors touching the exceptional
last block contribute at most \(k+85\) possibilities per word.
Thus the two factor ratios differ by at most a constant factor.

## The additional list

For each positive run at a receiving site, let b count its ticks
with positive left neighbor and let \(\chi\) indicate multiple
ticks with zero right neighbor. These are the [reversed transfer
records](support-mirror.md#a-record-available-at-the-end-of-a-run).
Write \(0^{b-1}1\chi\) for each record. We have \(1\le b\le n\)
by reflection. Each record costs at most its run length plus
one. The preceding zero pays for that bit, including at the
first run because the receiving site starts empty.

The code is prefix-free. A length-k record factor is determined
by \((n+1)k\) bits starting at its boundary, with at most
\((n+1)k\) exceptional starts too near the end. Conversely a
length-k bit factor needs at most k records and the initial
offset, with at most \((n+1)k\) exceptional starts. The ratios
therefore control each other within polynomial factors in n.
The [repetition criterion](support-repeat.md) gives an alternative
way to bound the cost of this list.
