# A single rectangle per reflection center

Let Z be a binary word of period P, indexed by all integers.
Put \(F=E(Z)\), \(D=E(Z(t),Z(-t))\), and
\(L=1+\lceil\log_2 P\rceil\), using cyclic factor scores.
The following test uses just the **ordinary** Z, read in
increasing order at both positions. No choice of orientation
is needed.

For dyadic \(K\le16P\) and integer \(-K\le h\le K\), try
two lengths \(0\le i,j<K\). Vary t on a lap and ask for

* one fixed i-letter word immediately before t,
* one fixed j-letter word immediately before \(h-t\),
* all four possibilities for \((Z(t),Z(h-t))\) among
  occurrences of this pair of preceding words.

Put \(A_K(h)\) equal to the **largest** \((i+1)(j+1)\) for a
yes, or zero if none. The lengths can be restricted to \(i\ge j\)
by exchanging the positions. They can also be restricted to
\(i+1,j+1\) powers of two, losing at most a factor four by
trimming the preceding words on the left. Define
\[
             B=\max\left(1,\max_K\frac{1}{K^2}
                      \sum_{h=-K}^K A_K(h)\right).
\]

**Theorem.** With absolute constants,
\[
                 D=O(F^4 L B),\qquad B=O(LD).                 \tag{1}
\]
In particular a constant number of reflection centers at
each scale can be omitted at constant additive cost to B,
however long their two preceding words. More generally one
can ignore a uniformly subexponential number of centers in
testing for subexponential growth.

Apply (1) to the [binary probes of the diagonal minima](rank-mask-lag-probes.md).
Under the ordinary mask pair assumption there,
\[
  \inf_b\limsup_n n^{-1}\mathbb E_{l,r}\log(F_r B_r)=0         \tag{2}
\]
suffices for subexponential counting. Here \(B_r\) uses the
single probe \(Z_r\), and \(F_r\) is its individual score.
Condition (2) is equivalent to using \(D_r\) in the average.
This leaves the growth of the test on packed laps open.

If \(B\ge T\ge16\), some scale has at least \(T/2\) centers
with \(A_K(h)\ge TK/8\). Indeed smaller contributions total
at most \(3TK^2/8\), and one center contributes at most \(K^2\).
Both preceding lengths plus one are at least \(T/8\) at
each such center. We may discard \(|h|<T/16\) and group
the remaining witnesses by their two rounded dyadic lengths,
losing a factor \(O(L^2)\). Thus exponential B forces
exponentially many distant centers with the **same pair of
exponentially long lengths**. Center values modulo P have
bounded multiplicity because \(K\le16P\).

## Two forward trees

For an integer s and an integer m consider the set
\[
     \mathcal T_m(s)=\{(Z[q:q+m],Z[s-q:s-q+m]):0\le q<P\}.
\]
Write \(T_m(s)\) for its size. For each \(0\le i,j<m\)
call the cell \((s,i,j)\) occupied when the two length-i
and length-j prefixes can be fixed while their next letters
run over all four pairs. Let \(C_m(s)\) count occupied cells.
The [two-tree inequalities](rank-mask-lags.md#the-extension-graph-at-two-different-lengths)
give
\[
       T_m(s)\le2mF+324F^4 C_m(s),\qquad
       C_m(s)\le L T_m(s).                                    \tag{3}
\]
In detail each complete graph contributes rank one and each
incomplete graph contributes zero. The number of complete
graphs in a cell is at most \((18F^2)^2\) by the
[special-prefix estimate](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
for the two separate projections, each a full ordinary factor
set. The second bound uses the
[charge to one tree](rank-mask-lags.md#charging-only-one-tree)
with at most P distinct leaves. These estimates only use
the set of paired words. The second coordinate need not
advance in step with the first as q changes.

The essential identity is
\[
                             h=s+i+j.                           \tag{4}
\]
Indeed the next letters are at \(q+i\) and \(s-q+j\).
Consequently occupation of the cell is exactly the test at
h with lengths i,j. At fixed h a success persists under
arbitrary shortening of **either** length, keeping the
endpoints fixed and adjusting s by (4).

## Averaging the start sums

Fix a dyadic k with \(k\le2P\). For **each** integer
\(-3k\le s\le-2k\), a paired k-factor of the reflected
word starting at q can be read from its member of
\(\mathcal T_{4k}(s)\). Read the first k letters on the
first side. On the second side reverse the k letters
starting at offset \(1-k-s\), which lies between
\(k+1\) and \(2k+1\). This ends within the \(4k\) letters
even for \(k=1\).

Write N for the reflected pair factor count. Thus
\(N(k)\le T_{4k}(s)\) for every such s. Sum (3) over s.
All occupied cells have \(|h|\le8k\), and a given h,i,j
specifies at most one cell. At a fixed h their number is
at most
\[
           \sum_{u=1}^{4k} A_{8k}(h)/u=O(L) A_{8k}(h),
\]
since \(u=i+1\) forces \(j+1\le A_{8k}(h)/u\).
Thus the number of cells summed over these start sums is
\(O(Lk^2 B)\). Divide by the number of start sums and by k
to obtain \(N(k)/k=O(F+F^4LB)\). Dyadic lengths up to \(2P\)
suffice up to a factor two by extending to the next power
of two, since lengths beyond P need never maximize the score.

## Why the test cannot cost much more

For each h take a maximizing pair of lengths if it exists.
By the shortening property these yield \(A_K(h)\) occupied
cells with \(m=K\) and \(-3K\le s\le K\). They are all
distinct, including across h by (4). Each \(T_K(s)\)
is at most \(6KD\). Indeed the first factor uses offsets
\([0,K)\) from q in the ordinary word, and the second uses
offsets \([1-s-K,1-s)\) in its reflection, in reverse order.
Both intervals fit in a common interval of length \(6K\)
for these s. By (3)
\[
                     \sum_h A_K(h)\le(4K+1)L\cdot 6KD.
\]
Division by \(K^2\) proves the second bound of (1).
