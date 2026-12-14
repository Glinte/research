# An open prefix can defeat every erasure choice

Use the [63-site open laps](rank-section-root.md) with one free
exterior support bit. They start at the packed root, make a
first return through all ones, and satisfy rank reflection
at every retained cut. They obey the native rules at even n.

There are two obstructions for the new tests.

* On the laps attaining the section lower rates, **every**
  triple \(T_i\) at \(17\le i\le61\) and every ordinary XOR
  \(T_i\oplus T_j\) with \(19\le i<j\le61\) attain at least
  those rates simultaneously. These are lower bounds of
  \(1.42968412400\) at odd widths and \(1.25240900607\)
  at even widths for the limsup of the n-th root of the
  factor score.
* On another family of such laps the three
  [tail comparisons](rank-birth-xor.md) at the pair 16,17
  with unit lag have lower rates **above 1.1429 at odd widths
  and 1.1008 at even widths**. This holds simultaneously for
  every [choice of erasures](rank-birth-excursions.md), even
  if chosen after seeing the entire lap. The same lower rates
  hold for both [unshifted triple comparisons](rank-triple-xor.md)
  at that pair.

All conclusions are for open prefixes. Neither construction
supplies a suffix of the stipulated total mass realizing the
free input. In particular these rates do not bound the period
from below for actual extenders or settle the average test.

## Translated triples

Use the programmed loop words of duration d distinguished by
the d-letter collision masks \(M_{17}\) in the
[open construction](rank-section-root.md#what-survives-the-return-test).
A d-word of \(T_i\), the starting piles at sites below i and
one initial support bit at i give the d-word of \(M_{17}\)
by [prefix replay](rank-triple-stream.md#the-state). For fixed
i there are only polynomially many initial choices.

For \(19\le i<j\le61\), the [moving zeros](rank-section-capacity.md#motion-of-the-holes)
give \(T_j(t)=T_i(t+j-i)\) throughout these loop intervals.
All sites of both triples are within sites 18 through 62.
The continuation supplies the needed margin after the last
loop. Thus the d-word of the ordinary XOR and at most
\(j-i\) initial bits give the d-word of \(T_i\) by successive
XORs. The loss is at most a constant times the same polynomial.
Dividing by d to get a factor score preserves both rates.

## A compulsory bit at the first differing gap

Use only sections with excess two at both ends. Each takes
468 ticks. In the [gap list](rank-section-capacity.md#a-list-of-hole-gaps)
from \(-2\) to 436 take step \(m=1\) for odd widths and
\(m=2\) for even widths. Let \(h=2+m\). Use short gaps h
and long gaps \(h+m\). Start and end short and never take
two consecutive longs. Every list is regular with both
endpoint bits one.

Compare two lists at the first different gap. It starts at
a common hole z, and the preceding gap was short. At offset
\(16+z\) site 17 is vacant. It receives \(H=h-1\) and
then takes one collision per tick up to the tick before the
next hole. At offset
\[
                        v=16+z+h+m-1
\]
the long choice has taken at least H **previous** collisions.
Thus \(W^s_{17}=1\) for every \(1\le s\le\min(H,b)\).
In the short choice this same tick is the next hole when
\(m=1\), or the first collision after that hole when \(m=2\).
In both cases \(W^s_{17}=0\) for every choice. In particular
the remaining erasures cannot hide this difference. The
first and last short gaps ensure \(20\le v\le448\).

For a section starting at S, \(W^s_{16}\) is zero throughout
offsets 16 through 450 since site 15 is absent. Thus the
difference survives XOR with that site even when it is
shifted by one tick either way.

To check the reflected comparison take \(n=468L+r\) with
\(r=17\) in the odd case and \(r=16\) in the even case.
Pad the front of the program by L regular sections of excess
two, so every section tested has an earlier one beginning
at \(S'=S-468L\). The [site 16 episode](rank-charge-seventeen.md#a-delimiter-visible-in-the-collision-bit)
born at \(S'+15\) has entering and returning counts two,
a wait of 435 and initial prefix mass 18. Its partner ends at
\(e^*=-S'-n+2\) by [episode reflection](rank-birth-positive.md#reflecting-an-episode).
It can mark only its final tick since at least one of the
two collisions is always erased. At \(t=S+v\) the reflected
tick \(-1-t\) lies \(v-r+3\) ticks before that end, between
one and 436 inclusive. It sees a compulsory zero. This also
applies if the dual assignment is used.

For the ordinary triples the witness is on \(t-1\), since
\(T_i(t-1)=W^1_i(t)\). The reflected triple at site 16 reads
\(W^1_{16}(2-t)\), now \(v-r\) ticks before the end. Again
this lies between one and 436.

## Counting the distinguishable loops

After the first short gap the remaining length \(438-h\)
is tiled by single short gaps or long-short pairs. The
numbers \(C(k)\) have \(C(0)=1\), zero for negative k and
\[
                 C(k)=C(k-h)+C(k-2h-m)\qquad(k>0).
\]
The two counts \(C(438-h)\) are
\(1435673806377205827401066451\) and \(33418772393420385783\),
respectively. Concatenate all lists of L sections in one
program. For each tested word the \(C(438-h)^L\) factors
of length \(468L\) at these starts are distinct. Their
first different section gives the witness above. The padding
is shared by the whole program. The n-th root of the score
therefore has limsup at least \(C(438-h)^{1/468}\), giving
the asserted rates. The program fits the open construction
for large L since this base is less than two.

The [tests](test_rank_triple_section.py) check the counts
by integer arithmetic, sample the actual programmed sections,
and verify the translated triples and witness positions.

    python3 -m pytest -q test_rank_triple_section.py rank_section_root_tests.py
