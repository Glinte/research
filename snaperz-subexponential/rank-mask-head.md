# A head repetition test on one number per section

Use the inverse packed lap of width \(n\ge17\) with root at
tick zero, ending just before its return at P. Write H for
the largest number of consecutive copies of a nonempty block
in the head pile word \(x_0[0,P)\), without wrapping.

The [sixteen-zero section](rank-charge-head.md#two-marked-charges-per-visit)
has visits \(0=S_0<S_1<\cdots<S_N=P\). Put
\(c_j=x_0(S_j)-16\), so \(S_j-S_{j-1}=466+c_j\).
Use the **linear** word
\[
                         C=c_1,c_2,\ldots,c_N ,
\]
putting the unique largest value \(c_N=n-16\) last.
Write J for the maximum integer exponent of an ordinary
power in C. Write \(J^+\) for the corresponding maximum
allowing the **very last letter** of a power to be larger
than expected. For example \(2,1,2,1,2,3\) counts for
exponent three in this second test. All occurrences are
nonwrapping.

**Exact identity.**
\[
            H=\max(4,J^+),\qquad J\le J^+\le J+1.              \tag{1}
\]
Thus the cost of the head repetition test below is controlled
by plain section repetitions as well. A large value of H has
to come from repeating complete section data up to one letter.
There is no bound here on how often that happens.
In [other closed cycles](rank-mask-head-cycle.md), even
one visit per lap can have unbounded excess. The construction
fails explicit packed restrictions.

## Decoding the repetitions

Let F be the head on inverse ticks 1 through 450 at width 17.
It has maximum 14. The head ticks strictly after \(S_{j-1}\)
through \(S_j\) are
\[
                B(c_j)=F\ (1,2,\ldots,16+c_j).
\]
Indeed the varying pile on the first ramp leaves the head at
offset one. The autonomous part is fixed. At offset 451 the
first sixteen piles are ones, and the head then increases by
one on every step through \(S_j\), by the
[section template](rank-charge-head.md#two-marked-charges-per-visit).
A marker is a value at least 17 immediately followed by one.
These occur precisely at joins, on the last letter of the
earlier block.

The root value n cannot appear in a repetition with exponent
at least two. Remove it. The word under study is then exactly
\[
                      B(c_1)\cdots B(c_{N-1})B(c_N-1).
\]
In computing \(J^+\) we can decrease the final value of C
by one too, allowing zero for \(n=17\). Indeed in a repetition
of exponent at least two using that position, its expected
value occurs earlier and is at most \(c_N-1\). This handles
the missing return tick.

Each relaxed power of exponent at least two now yields an
ordinary power in the head. Concatenate the corresponding
blocks and stop at the expected value of the final ramp.
The remaining suffix of that ramp need not be used.

Conversely, suppose the head reads \(U^s\) with \(s\ge2\).
If there is a marker, read its value minus sixteen at each
marker position. Include the last letter of the last copy
if a marker straddles the joins between U copies. The list
of positions repeats in every copy by equality of the letters
and their successors, with just this possible missing successor.
If the final letter was added, its ramp may still continue,
so the actual final section letter is at least the expected
one. These are consecutive sections, giving precisely a
relaxed power of exponent s.

Without a marker the entire power is in one block. Values
at least 17 occur at most once in that block and so cannot
occur in this power. The maximum exponent on the fixed word
\(F\,(1,\ldots,16)\) is four, by the finite test below.
Four copies of a 32-tick word already start at tick one.
Finally deleting the last copy of any relaxed power gives
an ordinary power, completing (1).

## Two binary comparisons per sampled edge

Choose \(1\le a<b<n\) and a set of internal edges other
than a and b. Let g be the maximum spacing after adjoining
0 and n to this set. On an edge i let
\(M_i=[x_{i-1}>0][x_i>0]\). Use cyclic factor score E,
the maximum number of distinct k-words divided by k.
Let Q be the largest score of the following **separate
binary words**, all in ordinary inverse time.
\[
    M_a\oplus M_b,\qquad
    M_i\oplus M_a,\quad M_i\oplus M_b
       \quad\text{for each sampled i}.
\]
Then the adjacent mask score D satisfies
\[
       D\le (J+4)^2
            \binom{n+g}{g}\binom{n+b}{b}^{\!3}
                        \operatorname{poly}(n,Q).               \tag{2}
\]
In particular one can take \(a=1,b=2\) and sample multiples
of \(\lceil\sqrt n\rceil\). For any \(g,b=o(n)\),
\(\log(JQ)=o(n)\) suffices for deterministic subexponential
counting from n alone by the [two-edge algorithm](rank-local-pairs.md).
The two growth estimates are open.

For a sampled i the three XORs together have score polynomial
in Q by [counting first disagreements](rank-block-breaks.md#counting-first-disagreements).
Indeed any two give the third, and a first disagreement changes
at least two. Given the first b piles at the start of the word,
we know \(M_a\), so the XORs supply \(M_i,M_b\). Advance the
prefix with \(M_b\) and repeat, as in the
[one-bit comparison argument](rank-mask-xor.md#recovering-an-individual-score).
This gives
\[
                     E(x_0,M_i)\le\binom{n+b}{b}
                                         \operatorname{poly}(Q).
\]
The same bound works at the exteriors using the first XOR
alone. Now use [the shared observation bound](rank-mask-exterior.md#reversing-the-observation-at-the-ends)
with \(A=x_0=P_1\) alone. The reversal calculation there
needs just this one mass. The power bound for A is (1),
so equation (5) there gives (2).

## One edge at a time between visits

Another sufficient test uses no binary comparisons. At each
sampled edge i make a word in **section time** whose j-th
letter is the binary string
\[
                    M_i[S_{j-1}+1,S_j+1)
\]
using cyclic ticks at the return. The length of the letter
recovers \(c_j\). With at least one sampled edge let V be the
maximum cyclic score of these words separately. For any
\(g=o(n)\), subexponential J and V suffice for the same
conclusion.

Indeed an ordinary k-word of \((x_0,M_i)\) is fixed by
k such consecutive letters and a starting offset in the
first, with at most \(n+450\) choices for this offset.
The head is supplied by the template. Thus
\(E(x_0,M_i)\le(n+450)V\), also for constant exterior masks
by projection. Apply the same shared observation bound.
This test retains the entire string between visits. It does
not assume that one bit per visit determines that string.
The [binary window test](rank-mask-hash.md#what-this-changes)
allows scoring one bit per visit by reading overlapping
windows consisting of several such strings.

## A smaller exact scan

Use the [exterior scanner](rank_mask_exterior.cpp) with
`--head` to measure H while indexing only one letter
per section. The output gives width, 1, lap length,
exponent, start, length and period. The last three fields
are in ticks. The reported length is exactly the exponent
times the period.

~~~sh
g++ -std=c++17 -O3 rank_mask_exterior.cpp -o /tmp/exterior
/tmp/exterior --head 63
/tmp/exterior --prefix 42 1
/tmp/exterior --head 42
~~~

During one lap append \(x_0-16\) whenever the head is at
least 17 and site 1 is empty, starting just after the root
and including the return. This tests the marker, since
the next head will be one exactly when site 1 is vacant.
Decrease the final letter by one for the omitted return.
Start with the four fixed copies of period 32. For any
improvement, a relaxed repetition of period p has at
least four full exact copies followed by all but possibly
the last letter of another copy. Use the
[maximal interval scan](rank-mask-exterior.md#measurements-on-the-ordinary-clock)
on the section letters. Extend each maximal run one more
position on the right if the next letter is larger than
its periodic prediction. This suffices even if p was not
minimal. The least period of the exact part divides p by
comparison of the rotations of a whole primitive block.
The next prediction therefore agrees for both periods.
A maximal extension keeping the least period either
includes that final letter or has this same comparison
at its right end. Expanding the first complete section
block supplies the period in ticks.

The simulation still takes \(O(nP)\) work. The subsequent
search takes \(O(N\log(2N)+n)\) work and the whole procedure
uses \(O(N+n)\) space, where \(N\le P/467\). The limit on
signed 32-bit indices now applies to N, and tick counts use
64 bits. This is a measurement tool.

The [tests](test_rank_mask_exterior.py) enumerate all lags
on the fixed template, verify its expansion through width
31 and compare both scans through width 32 and at 37, 42,
45 and 50. At width 31 the maximizing interval starts at
48,263 with period 467. There are five complete sections
of this length, followed by a sixth rise which continues
to 18 after reaching 17. The last-letter allowance makes
the exact head exponent six.

| Width | P | H | Start | Period |
|---:|---:|---:|---:|---:|
| 31 | 115,318 | 6 | 48,263 | 467 |
| 42 | 185,444 | 10 | 1 | 468 |
| 49 | 94,695,837 | 12 | 13,024,070 | 467 |
| 56 | 926,640 | 13 | 142,401 | 468 |
| 63 | 209,109,131 | 12 | 37,094,570 | 467 |
| 72 | 3,778,640 | 11 | 153,223 | 468 |

These finite maxima leave the asymptotic question open.

## How many strings occur between visits?

For the section test take all positive multiples of
\(\lceil\sqrt n\rceil\) below n as the sample. The spacing
bound and (5) of the [exterior estimate](rank-mask-exterior.md)
give deterministic counting in
\[
           \exp(O(\sqrt n\log n))\,(JV)^{O(1)}
\]
bit work. The analogous bound uses Q instead of V for the
two XORs with the first two edges. These are bounds on the
existing counter, with no prior computation of the scores.

Use the same binary to **measure** V by simulation.

~~~sh
/tmp/exterior --sample 63
~~~

Each line reports the width, edge, number N of sections,
number of distinct single letters, maximizing k-word count
and k. At each sampled edge store the collision string
between successive visits packed into bytes with a final one
to distinguish lengths. Intern equal strings. The last
letter has strictly greater length than all earlier letters
since it ends at the root. Consequently for \(1\le k\le N\)
the \(k-1\) wrapping factors are distinct from each other
and from every nonwrapping factor. Each contains the unique
last letter at a different nonfinal position. In suffix
order on the linear word, count suffixes whose common
prefix with their predecessor has length less than k.
This gives the cyclic k-word count exactly. The \(k-1\)
short suffixes cancel the \(k-1\) missing wrapping words.
Lengths beyond N cannot improve the score.
The [literal checks](test_rank_mask_exterior.py) enumerate
cyclic factors at the sampled edges of eight small widths.

| Width | Sections N | Edge attaining V | V | H |
|---:|---:|---:|---:|---:|
| 31 | 246 | 18 | 228 | 6 |
| 37 | 824 | 21 | 778 | 5 |
| 42 | 395 | 28 | 367 | 10 |
| 45 | 1,557 | 21 | 1,482 | 9 |
| 49 | 201,981 | 28 | 177,259 | 12 |
| 50 | 936 | 24 | 753 | 11 |
| 52 | 3,250 | 24 | 2,733 | 10 |
| 56 | 1,972 | 24 | 926 | 13 |
| 63 | 445,970 | 24 | 401,821 | 12 |
| 69 | 2,394 | 27 | 1,210 | 11 |
| 72 | 8,042 | 27 | 5,921 | 11 |

Every maximum in this table occurs at **k equal to one**.
At width 63 the score at edge 8 is \(396098/9\), with just
20 different letters. Moving to edge 24 already gives
401,821 different letters, over 90 percent of the number
of visits. The small head exponents give little evidence
for a small V. These observations do not decide the rate
as n increases.
