# Querying the two Dyck orders on demand

The [native combs](terminal-recursion-dyck.md) give exact recursive
names for the leaves. They also allow individual queries on the
lexical and time matchings without generating all leaves, enumerating
a lower ordinary lap, or expanding long runs of equal-height
pulses. The dependence on other queries can still be extensive.

At mass two there is just the empty name. Use the same letters
\(E_i,S_i,L_{i,a}\) as in the comb construction to extend name
\(i\). Each name at mass \(r\) has \(r/2-1\) letters. The
all-one leaf is obtained by appending \(L_0\) each time. Write
\(s,h,\ell,f,m,G\) for the runs, heights, half-lengths, ordinary
leaf successor, temporal match from \(U\) to \(D\), and induced
permutation. Use a plus sign for data two particles higher.

## Lexical slots and short calls

The run after \(D_i\) has slots \((i,d)\) with
\(1\le d\le s_i\). Pairing in lexical order gives the following
locations of the new \(U\) labels.

| Label | Leaf | Slot |
|---|---|---|
| \(S_i\) | \(L_{i,\ell_i-1}\) | 1 |
| \(L_{i,a},\ a>0\) | \(L_{i,a-1}\) | 1 |
| \(E_i\) | \(L_{i,0}\) | 2 |
| \(L_{i,0}\) | \(L_{j,0}\) | \(d+2\) if the old \(U_i\) was at \((j,d)\) |

Indeed each \(D_{L_{i,a}}\) first closes immediately.
The next two pending opens are those at \(S_i\) and \(E_i\).
The former closes at the second slot of \(L_{i,0}\), and the
latter takes over the old open at \(i\). Recall that the label
on a closing step is the lexical predecessor of the matched
opening label. Thus even the inherited labels use just the table
above. Heights increase by zero at \(E_i\), one at \(S_i\)
and two at each \(L_{i,a}\).

This suffices to query \(f^+\) by the comb rule using \(f,m\)
on lower labels. Inverting that rule uses \(f^{-1},m^{-1}\).
To find \(G\) or its inverse at the same mass, take the next or
previous \(U\) in time order and apply the temporal matching
in the corresponding order. Skipping consecutive \(D\)'s takes
at most \(r-1\) successor or predecessor calls by height.

## Temporal matching by comparing lower peaks

The upper motion on every cycle is a concatenation of blocks
indexed by a cycle of lower \(G\). At \(i\), starting with
\(D_{S_i}\), the word is
\[
 D\,(DU)^{\ell_i}\, U^{s_i+1}\, D^{k_i},
 \qquad k_i=h_{G(i)}-h_i+s_i.
\]
This is the consecutive list of new leaves followed by the
skipped \(E\)'s. Call \(h_i+2\) the peak and \(h_i-s_i\) the
valley. There are \(\ell_i-1\) immediate \(UD\) matches at the
peak. They pair the sole slots of \(L_{i,a}\) for \(a>0\) with
the next \(D\) at \(L_{i,a-1}\), giving half-length one.

For a remaining slot \((L_{i,0},d)\) let \(H=h_i+3-d\) be
its opening height. Follow \(G\) to the first later block
\(j\) with peak at least \(H\). This exists by cyclicity. The
closing \(D\) lies on the ascent into that peak.

* At equality its label is \(L_{j,\ell_j-1}\).
* One site below the peak its label is \(S_j\).
* At a lower site use \(E_b\), where \(D_b\) is the corresponding
  step in the skipped lower \(D\) run. From the leaf containing
  \(U_p\) for \(p=G^{-1}(j)\), this requires
  \(H-h_p+s_p\) ordinary lower leaf successors.

Conversely, an unmatched-by-the-short-rule \(D\) at height
\(H\) lies on such an ascent out of some block \(p\).
For \(S_j\) or the first \(L\) in that list use
\(p=G^{-1}(j)\). For \(E_b\) it is the label of the most
recent lower \(U\) before \(D_b\). Go backwards from
\(p\), inclusive, to the first block \(i\) of peak at least
\(H\). The opening slot is \((L_{i,0},h_i+3-H)\). Its
half-length equals the number of \(U\)'s on the excursion,
\[
  H-h_i+s_i + \sum_{a\in(i,p]}(\ell_a+1+s_a).
\]
The sum uses the intervening blocks in lower time order and is
empty if \(i=p\). Both matching directions only call operations
on smaller names, apart from the lexical slot lookup, which
uses only smaller lengths. This gives a well-founded recursion.

## Skipping runs

For \(3\le a<\ell_i\), the slot of \(U_{L_{i,a}}\) lies in
\(L_{i,a-1}\). The next slot is in \(L_{i,a-2}\) and has
an immediate temporal match. Thus
\[
              G^+(L_{i,a})=L_{i,a-3}.
\]
This gives a direct jump to the residue modulo three. In a forward
or backward search through insufficient peaks all these heights
agree. In a sum of half-lengths every such term is one except
possibly at \(a=\ell_i-1\), and the run is one except at
\(a=0\). The endpoint corrections therefore take constant many
queries. This also applies to the top-level count, starting and
stopping at the all-zero tuple. At width twenty the 73-step
top-level cycle uses one ordinary advance and one jump.

## Resources

With full memoization write \(Q\) for the total number of distinct
query keys of the [implementation](terminal_recursion_sparse.py)
across all masses, including \(G,G^{-1}\). Its call and loop count
is polynomial in \(n\) times \(Q\). In particular, even a long
peak search has this bound in aggregate. For a fixed height,
excursions of the temporal matching are disjoint. A block
traversed in the interior of a search has peak strictly below
that height and can therefore occur in at most one such
excursion. Each inspected block entails a \(G\) or \(G^{-1}\)
query, and there are at most \(n\) heights. End blocks cost
constant many iterations per match. Other loops are bounded by
height or by the number of distinct top-level advances. For the
latter, consecutive arithmetic jumps are impossible since each
ends at a residue below three.

Every index and clock fits in \(O(n)\) bits by the composition
bound. Names have \(O(n^2)\) bits, so ordered dictionaries suffice
for polynomial overhead in bit work per operation. This proves
subexponential work whenever \(\log Q=o(n)\). There is no such
uniform bound here. The full-tree count still supplies an
exponential upper bound on \(Q\).

Run `python3 -m unittest test_terminal_recursion_sparse` for all
individual query comparisons through mass sixteen and packed checks
through mass thirty-four.
