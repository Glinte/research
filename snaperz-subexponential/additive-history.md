# Adding three compressed histories

Let \(A,B,C\) be equal-length words of integers satisfying
\(A+B=C\) at every position. Give each a binary concatenation
grammar with at most \(g\) rules, counting terminal rules.

**Theorem.** The joint word of triples has at most
\(O(g^{10} k)\) distinct length-\(k\) substrings, uniformly
in the length of the words and the sizes of the letters.
There is a deterministic polynomial-time test for \(A+B=C\)
given just the three grammars. It finds the first discrepancy
if there is one, and can output a polynomial-size joint grammar
through the last correct position.

**Sharper bound.** The [first disagreement argument](rank-block-breaks.md#counting-first-disagreements)
gives \(O(g^3k)\) distinct joint factors. Repeat the three
words periodically. Each cyclic score is at most \(g+1\)
by the grammar seam count below. At a first disagreement
of triples, at least two coordinates differ because any two
coordinates determine the third. Apply the argument with
zero delay and ambiguity one. This also applies to the
matched prefix in the algorithm, since taking a prefix
does not increase any nonwrapping score. The original
proof below gives more information on possible alignments
used by the [layered argument](additive-layers.md).

The relation matters. Two independent periodic indicators with
coprime periods \(m,m+1\), each having one pulse per period,
have grammars of size \(O(\log m)\) on two joint periods.
But the joint word has at least \(m(m+1)\) different factors
of length \(m+1\), by reading the two phases.

## Templates and relative shifts

Write \(D=g\). Each individual word has at most \(D j\)
factors of length \(j\). A factor of length at least two
straddles the seam of a rule, by descending until the first
split inside it. The rule and split length suffice. Consequently
the desired bound for \(k<100D\) follows by multiplying the
counts for \(A,B\).

For larger \(k\) set \(H=\lfloor k/(100D)\rfloor\).
Ignore at most \(2k\) starts too close to the ends to take
a margin of \(k\) on either side. Each enlarged window has
length \(3k\), so in each word it occurs inside one of at
most \(g\) templates of length at most \(6k\). Take the
\(3k\) positions nearest each side of the rule seam, or the
whole side if shorter.

Group the starts by their three templates and, within each,
the bin of \(H\) consecutive positions containing the start
of the central factor. There are \(O(g^6)\) groups. Fix a
group and choose one member as origin for all three templates.
Use \(A(t),B(t),C(t)\) for their letters relative to those
origins. For a member with starts \(a,b,c\), each of absolute
value below \(H\), put \(d=b-a, e=c-a\). All the resulting
shifts \((d,e)\) satisfy

\[
   A(t)+B(t+d)=C(t+e),\qquad -k+H\le t<2k-H.              \tag{1}
\]

In particular \((0,0)\) is present. If there are at most two
shifts, or if all shifts lie on one of the lines \(d=0\),
\(e=0\), \(d=e\), at most \(O(H)\) different central words
occur. In the line cases two starts agree, and the two
corresponding factors determine the third.

## All remaining templates are locally periodic

Let \(E\) denote forward translation by one position.
Subtracting the origin in (1) gives
\((E^d-1)B=(E^e-1)C\). Two shifts \((d,e),(f,h)\)
therefore give a common annihilator for \(B,C\), hence for
\(A\), with Laurent polynomial

\[
 F(X)=(X^d-1)(X^h-1)-(X^f-1)(X^e-1).
\]

We can choose \(F\ne0\). Indeed if it vanishes, substituting
\(X=\exp(u)\) and comparing degrees two and three gives
\(dh=fe\) and \(dh(d+h)=fe(f+e)\). Two distinct nonzero
shifts must then lie together on one of the three exceptional
lines. If every pair does, all shifts lie on the same line.

The exponents lie in \([-4H,4H]\), giving a recurrence of
order \(r\le8H\) after translation, with nonzero coefficients
at both ends. It holds on the middle interval
\([-k+8H,2k-8H)\) wherever all its arguments lie there.
Indeed elimination uses shifts of (1) by at most \(2H\).
Extend each middle interval to a bilateral sequence by the
recurrence. Now (1) holds for all integer \(t\), since each
difference satisfies the same recurrence and vanishes on at
least \(r\) consecutive positions. The extensions include
all the original central factors.

In each template at most \(Dr\) different length-\(r\)
factors occur. Among the first \(Dr+1\) such starts in
the middle interval two agree, since \(Dr\le 8k/100\)
leaves ample room. Their positive distance is a period of
the entire extension by recurrence in both directions. We
will also use this argument for **any** recurrence of order
at most \(8H\) on an extension.

## Bounding the number of phase choices

Expand all three periodic sequences on a common period in
the Fourier basis \(\lambda^t\), with roots of unity
\(\lambda\). Write \(a_\lambda,b_\lambda,c_\lambda\)
for the coefficients. Then

\[
 a_\lambda + b_\lambda\lambda^d=c_\lambda\lambda^e     \tag{2}
\]

for every shift in the group. Ignore frequencies absent from
all three. Each remaining frequency occurs in two or three
words. If present only in \(A,B\), its order divides every
\(d\). For \(A,C\) it divides every \(e\), and for
\(B,C\) every \(d-e\).

At a frequency present in all three, the right side of (2)
lies on two circles with distinct centers \(0,a_\lambda\)
and radii \(|c_\lambda|,|b_\lambda|\). There are at most
two points. When both occur, the frequency splits the shifts
into two parts. **The same split** is given by any of
\(\lambda^d,\lambda^e,\lambda^{d-e}\), since each determines
the others by (2). Let \(b\) count the distinct splits, ignoring
repetitions.

We prove \(2^b=O(D^2)\). Suppose \(b>0\), let \(P\) be
the primitive period of \(B\), and set \(m=\gcd_{(d,e)}d>0\).
For a splitting frequency of order \(q\), the split records
the two residues of \(d/m\) modulo
\(q/\gcd(q,m)>1\). Every prime divisor of this modulus gives
the same split. Indeed the numbers \(d/m\) include zero
and have gcd one, so reduction modulo that prime cannot
collapse the two residues. Thus different splits have coprime
reduced moduli. Choose a distinguishing prime per split.

For any one split, the orders of its frequencies divide
\(P\) with at least one factor of each of the **other**
\(b-1\) primes removed. At such a prime their exponents
are at most the exponent in \(m\), and the distinguishing
frequency for that prime has strictly larger exponent in
its order, which divides \(P\). Hence this split contributes
a sequence of period at most \(P/2^{b-1}\). All frequencies
fixed under the \(d\) shifts together have period at most
\(P/2^b\). The remaining frequencies of \(B\) occur only
in \(B,C\). Repeat the prime argument using \(d-e\) in
place of \(d\), with the same splits, to bound their common
period by \(P/2^b\) too.

The sum of periodic sequences satisfies a recurrence of
order at most the sum of their periods, using the product of
the factors \(E^u-1\) for those periods \(u\). Thus \(B\)
has a recurrence of order at most \((2b+2)P/2^b\).
Take the smaller of this order and the original order \(r\).
The repetition argument gives \(P\le D(2b+2)P/2^b\), so
\(2^b\le 2D(b+1)\). This proves the claimed polynomial bound.

## Counting the remaining phases

Refine by the \(b\) splits. Within a class take any one
shift \((d_0,e_0)\) as reference, replacing \(B(t),C(t)\)
by \(B(t+d_0),C(t+e_0)\) and subtracting these offsets
from the shifts. Let \(p,q,r'\) be the least common multiples
of the frequency orders shared by \(A,B\), by \(A,C\) and
by \(B,C\), respectively. Include triple frequencies in
each list and take the empty lcm to be one. Now

\[
           p\mid d,\qquad q\mid e,\qquad r'\mid d-e.
\]

If any one of the three differences is always zero, two
factors again share a start, giving \(O(H)\) possibilities.
Otherwise all three moduli are at most \(4H\), by taking
differences of the original offsets.

The period of \(A\) is exactly \(\operatorname{lcm}(p,q)\).
It also has a recurrence of order at most \(p+q\), by its
frequency list. Thus its period is at most \(D(p+q)\).
The two analogous estimates hold for the other pairs of
moduli. For \(u=\max(p,q,r')\), the two pairwise lcms
involving \(u\) are both multiples of \(u\) of size at most
\(2Du\). The common period is at most \(4D^2u\).

Every triple of central factors in this class occurs at
one common start on these periodic sequences. Indeed, relative
to the start on \(A\), take a shift congruent to zero modulo
\(p,q\) and to \(d\) modulo \(r'\). The congruences are
compatible since \(q\mid e\) and \(r'\mid d-e\). This
preserves \(A\) and gives the prescribed phases of \(B,C\)
frequency by frequency. Counting the common phases, split
classes and template groups proves the theorem's factor bound.

## Testing and building the joint word

The [implementation](additive_history.py) uses the
[online predictor](local-history.md#4-bounding-the-number-of-phrases)
on the single word of triples. At a requested literal read the
three supplied symbols and check the sum. Given a proposed
copy from an earlier position of the joint word, compare each
supplied word against **itself** at the two positions by
[compressed equality](local_history_words.py). Accept the copy
through their shortest common extension, capped at its proposed
length. Every accepted triple already passed its sum test at the
source. If the copy stops early, take the next triple literally.
Halt at the first incorrect literal or at exhaustion.

Let \(L\) be the length of the longest correct prefix. The
three input grammars restricted to that prefix have size
\(O(g)\) each, since a single descent to a cut exposes at most
one whole subtree per level. Hence the prefix of joint triples
has substring ratio \(O(g^{10})\), even on a failed test.
The predictor makes polynomially many rounds in this ratio
and \(\log(L+2)\), with at most one final unsuccessful round.
Its history is the requested grammar. Input words can be put
in the shared balanced table by processing the original rules
in order using balanced concatenation. All grammar operations
and integer comparisons take polynomial bit work, since the
logarithms of input lengths are \(O(g)\).

The [tests](test_additive_history.py) include a failure only
on the last of \(3\cdot2^{26}\) positions. The three-stream
condition is important for the joint grammar. For four streams
with \(A+B=C+D\), setting \(C=A,D=B\) already allows the two
independent pulse trains above.
