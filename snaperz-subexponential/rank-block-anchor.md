# Replaying from a neighboring block with few particles

Partition the sites into consecutive nonempty blocks. No bound on
the number of blocks is needed. The [reflection argument](rank-block-reflection.md)
gave a subexponential cost for blocks of width \(o(\sqrt n)\).
For a partition we can now take **any widths up to \(o(n)\)**.
For the auxiliary bound on the prefix masses at the partition
cuts there is no width restriction at all.

Use the inverse packed trajectory of width n starting at the
packed root. Write \(P_i(t)\) for the mass before site i and
\(S_{lr}(t)=P_r(t)-P_l(t)\) for the total in a block \([l,r)\).
Write \(g\) for the largest number of distinct length-k factors
divided by k, maximized over positive k with minimum one. Apply
it to times 0 through \(p-1\), without wrap. Put
\[
  G=\max_{[l,r)} g(S_{lr}(t), S_{lr}(-t)),\qquad
  J=\max_{[l,r)} g(P_l(t), P_r(t)).
\]
A pair inside g means a joint letter. The maximum is over
blocks of the partition. Use periodic indexing in the readings.

**Theorem.** For any sequence of partitions,
\[
                     \log G=o(n)\quad\Longleftrightarrow\quad
                     \log J=o(n).
\]
If also the maximum block width is \(o(n)\), either condition
suffices for deterministic subexponential counting from n alone.
The [site counter](local-history.md) needs neither the partition
nor any of the mass readings. Growth of G remains open.

The key is a bound involving only short pieces of the **ordinary
totals** in the partition. Let
\[
 \begin{split}
 A&=\max_{[l,r)}\#\{\text{cyclic factors of length }2n+1
                                 \text{ in }S_{lr}\},\\
 H&=\max_i\#\{\text{cyclic factors of length }n+1
                                 \text{ in }P_i\}.
 \end{split}
\]
Here i ranges over the partition cuts, including 0 and n. Count
the factors themselves, with no division by length. For every
integer \(1\le K\le n\), with \(m=\lfloor n/K\rfloor\), we have
\[
 \begin{split}
 A&\le H^4,\qquad
 H\le K(n+1)\binom{n+m}{m} A^{K+1},                         \tag{1}\\
 G&\le(n+1)(J+1),\qquad
 J\le(n+1)H(G+1).                                          \tag{2}
 \end{split}
\]
Thus even for the short words alone, \(\log A=o(n)\) and
\(\log H=o(n)\) are equivalent. The short test does not require
the ordinary and reflected words to be supplied together.

## Starting a clock from few particles

Use the [column identity](rank-block-reflection.md#columns-between-two-clocks).
For one block write \(L=z_l,\ R=z_r\), where
\(z_j(u)=u+n-P_j(u)\). Mark column a at u if
\(R(u)<a\le L(u)\). The number of marked columns is \(S(u)\),
the block total. Each column has a single interval of marked
ticks of length \(S(1-a)\).

The [clock replay](rank-block-reflection.md#reconstructing-the-block)
recovers the two exterior prefix words **without any interior
piles**. To see precisely what is needed, start at tick v and
use times and column indices relative to v. Specify

* \(R(v)-v\), in \([0,n]\),
* the nondecreasing list of departure times relative to v of
  all columns marked at v, in increasing order of column,
* the inputs \(S(v+u)\) and \(S(-v-u)\) for \(0\le u\le 2n\).

Each departure time is in \([1,n]\). Indeed a marked column a
satisfies \(a\le L(v)\le v+n\) and must leave by tick a since
\(R(a)\ge a\). If at most m particles are present initially,
the list therefore has at most \(\binom{n+m}{m}\) possibilities,
padding at the front by zeros.

When the block is nonempty, R advances by at most its present
total, so count the departures at the next tick to get its
increment. When empty it advances by one. The next total gives
the new L by addition. A newly marked column a at tick u has
departure time \(u+S(1-a)\). The needed reflected indices
\(a-1\) range from v to at most \(v+2n-1\) during n steps.
Keeping the newly computed departures allows iteration. Thus
the data suffice to recover both prefix masses through \(v+n\).
Both input words together cost at most \(A^2\) choices, since
a reversed cyclic word of a fixed length has the same number
of factors. We use this product bound only at short lengths.

## Transport to an arbitrary cut

Fix a partition cut i and consider all starts v. If there are
fewer than K blocks before i, add their ordinary total words
to get \(P_i\) directly. This costs at most \(A^{K-1}\) choices.

Otherwise take the K blocks immediately preceding i. At tick v
their total mass is at most n, so some one of them contains
at most m particles. **The block can be chosen anew at each
start.** Identify it in K ways and recover its right prefix
word on v through \(v+n\) as above. Add the ordinary total
words of the intervening blocks in the partition, using at most
\(A^{K-1}\) further choices. This proves the upper bound on H.
The other inequality in (1) follows since two length-\((n+1)\)
words from each endpoint cover the \(2n+1\) letters needed to
compute a block total word.

The argument also works from the right, with subtraction in
place of addition. It never uses a separate starting row for
any intervening block. Charging such a row per block could lose
the subexponential bound.

## From short starts to long factors

Fix a block and a start t of a k-factor. Take \(P_l\) from
\(t-n\) through t in at most H ways. Take the joint total and
reflection from t through \(t+k+n-1\), in at most
\((k+n)(G+1)\) ways. The latter counts cyclic factors, including
lengths above p by counting starts.

We now know \(L(t),R(t)\) relative to t. Each initially marked
column a has \(a>R(t)\ge t\), while \(L(t-n)\le t\).
Hence its entry tick is the first tick of the supplied left
prefix word where L reaches a. Add its known length \(S(1-a)\)
to get the departure time. The same clock replay now gives
the full k-factor of the two prefix masses. Dividing by k
proves the upper bound on J in (2). In the other direction
the two prefixes on \(t-n,\ldots,t+k-1\) give the joint
mass reading by [particle retiming](rank-clock-waves.md#one-comparison).
This proves (2).

If \(\log A=o(n)\), take any fixed K in (1). The upper limit of
\(\log H/n\) is at most \(O(\log(2K)/K)\) by the binomial bound.
Send K to infinity. In particular \(\log G=o(n)\) implies this
hypothesis because \(A\le(2n+1)(G+1)\). Now (2) proves the
equivalence.

Finally a joint prefix factor and an initial list of piles
determine a whole block history by
[inverse flux](local-history.md#1-enough-local-information).
For width b there are at most \(\binom{n+b}{b}\) initial lists.
Thus the [site counter](local_history.py) takes bit work polynomial
in \(n,H,G,\binom{n+b}{b}\) for maximum block width b. This includes
finding the first return, the midpoint indicator and the pulse
count.

## Checks

The [replay tests](test_rank_block_anchor.py) recover both
boundary words using only the clocks, the selected short inputs
and the long joint reading. They check every spatial block and
every starting tick through width 13, then vary the partition
and budget at selected widths through 21. The replay includes
cyclic margins, empty blocks of particles and intervals longer
than one lap.

    python3 -m unittest test_rank_block_anchor test_rank_block_reflection
