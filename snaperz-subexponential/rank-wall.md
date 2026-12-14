# Repetition from ordered site updates on either side of a moving wall

Suppose an internal rank \(Y=P_j\) on a legal width-n trajectory
has period d at times \(0,\ldots,T\), with \(1\le d\le T\).
The neighboring [marks](rank-repeat.md) use the positions of
\(X=P_{j-1}\) and \(Z=P_{j+1}\) at ticks \(1,\ldots,T\).
\[
 A(t)=[X(t)=Y(t-1)=Y(t)],\qquad
 B(t)=[Y(t)=Y(t-1)<Z(t-1)] .
\]

Here is a sufficient condition for one of the marks to have
period \(qd\) for subexponential q. It uses the order of the
**site occupancies** on each side and works for both width
parities. The criterion allows every rank position and every
site occupancy to vary across the copies of a phase.

Choose either side. Use n sites throughout, padding with zeros.

* For A, form the occupancy rows of the first \(j-1\) particles
  in **reverse** time. The mass m is \(j-1\).
* For B, form the occupancy rows of the particles strictly
  following Y in **forward** time. The mass is \(n-j\).

Write the resulting rows as \(x(t)\), numbered from zero in
the chosen direction. Use input times \(0\le t<T\).
Compare observations with the same phase modulo d.

1. Mark a site i **ambiguous** if two equal input prefixes
   through i give different outputs at i on the next step.
   Retain i and \(i+1\).
2. At every other site compare observations with equal input
   prefixes strictly before i. Retain i if a smaller input at
   i can yield a strictly larger output there.

Let R be the retained sites, \(r=|R|\). Choose any one phase
and take the minimum occupancy of each retained site over rows
of that phase, including the final row if applicable. Let k be
the largest number of retained sites simultaneously above
these minima on a row of this phase.

**Theorem.** The entire chosen side, hence its mark, has a period
\(qd\) throughout the interval, with
\[
  1\le q\le 1+n(m+1)D,\qquad
  D=\sum_{u=0}^k\binom{r}{u}\binom{m}{u}\le\binom{m+r}{r}.
\]
The actual number of different R-tuples at the chosen phase may
replace D. When two full rows at that phase coincide, \(q\le D\).

Thus \(k=o(n)\) suffices for subexponential q, in particular
\(r=o(n)\) suffices. For \(k>0\) the logarithm of the sum is
\(O(k\log(1+n/k))\). Each term chooses the exceptional sites
and assigns them positive increments with total at most m.
Allowing all r sites gives the final binomial by stars and bars.

If one side satisfies this condition uniformly on each relevant
repetition in the packed lap, the [one-mask bound](rank-repeat.md)
has subexponential H. One can also choose between this criterion
and the [rank sections](rank-repeat.md#how-many-positions-does-one-mark-need)
separately on each repetition. The packed counter does not need
the sets R as input. Control of k on general packed intervals and
the growth of the adjacent position factor ratio W remain open.

## Why these two orders work

At a given phase, the entire row update is injective. Its prefix
through site i is determined by the input through \(i+1\) when
present. Both facts hold for the two different walls below.

**Left side.** At the inverse step use the position b of Y on the
target row, its old position in forward time. Undo the sweep on
sites \(0,\ldots,b\), as in the
[inverse wall rule](rank-periodic-left.md#an-inverse-sweep-up-to-a-moving-boundary).
No particle in the prefix starts above b. This is a fixed-width
inverse sweep with known empty padding. Put \(s_i=[x_i>0]\).
Writing \(F_{-1}=0\), the formula for the output is
\[
       x'_i=x_i+F_{i-1}-F_i,\qquad
       F_i=[i<b]\left(x_i(1-s_{i+1})-s_i\right)
\]
with zero exterior support. This follows by the
[inverse support rule](ring-support.md#counting-and-composing).
It proves the required prefix dependence.

At any site \(i<b\) the only information from the right is a
bit. For fixed input strictly before i and positive local input
u, the output is \(F_{i-1}+1+u s_{i+1}\), and \(F_{i-1}\)
is fixed on the positive inputs. At zero input the carry can
change since it sees the zero at i. The order test therefore
also compares zero with positive inputs.

In particular, when both \(s_i\) and \(s_{i+1}\) are fixed
within each phase, neither test can fail at i. This also holds
at \(i=b\), whose output is \(x_i+F_{i-1}\), and cells above
b are empty. Ambiguity at i requires variation of \(s_{i+1}\)
within a phase. Thus if only v sites have support varying
within any phase, the retained set lies in those sites and
their immediate left neighbors, giving \(r\le2v\).

**Right side.** At a forward step let a be the updated position
of Y. Every particle on the chosen side starts at or above a.
Add one unit at a, sweep the suffix from site a forward and
remove one at a. The added unit is its first rank and stays
fixed. It provides exactly the updated left control to the
first follower. This construction is injective by invertibility
of the cell sweep. A site with value u just before its own gate
produces zero for \(u=0\), \(1+x_{i+1}\) for \(u=1\), and
\(u-1\) for \(u\ge2\), before removing the added unit.
The last site simply retains its value before removal. Thus
through site i only the inputs through \(i+1\) are used.

In either order the wall on every step is determined by the
phase. An ambiguous site must have a right neighbor. A period
\(qd\) on the rows carries over to the mark by reading the
occupied extreme and Y at the required times.

## Removing the sites with ordered responses

Cut after every site that is not ambiguous. At a cut, the whole
output through the cut is determined by the input prefix and the
phase. Earlier outputs use at most one site of lookahead, and
the output at the cut is unambiguous. Thus the prefix at any
cut follows a deterministic map on the observed inputs of each
phase. No definition on missing inputs is needed.

Between cuts every component of size at least two is retained
in full. A discarded component is a singleton. For this site,
given the strictly preceding input prefix and the phase, the
map from observed input values to output values is nondecreasing.

Sample at times \(a+td\) for the chosen phase \(0\le a<d\).
At any cut the sampled prefix follows a deterministic partial
map. Its finite trajectory consists of distinct rows until
a repetition, then follows a cycle. The intervening d ticks
of each step on a cycle can be repeated as well.

**On a cycle**, projection to the retained sites of that prefix
is injective on the sampled states. Suppose two different cycle
states have the same retained values. Their first differing
site must be a discarded singleton. Everything before it agrees
forever since the preceding prefix ends at a cut. Start with
the smaller of the two values at the singleton and advance by
the positive number of sample steps to the larger one. Iterating
that displacement produces nondecreasing values by the scalar
order at every intervening tick. The cycle would have to return
to the strictly smaller starting value. This proves injectivity,
so every such cycle has length at most D.

**Before a cycle**, let M be the number of sampled rows. At a
cut use the index of the first sample on the cycle, or M if all
the sampled states there are distinct. Begin with zero for the
empty prefix. On adding a component, its index is at most the
preceding index plus the following charge.

* For a retained component charge D. After the preceding index,
  equality of retained values through the new cut implies
  equality of the whole new prefix. The preceding prefix is
  on a cycle and the new component is retained in full.
  Thus at most D samples can pass without repetition.
* For a discarded singleton charge \((m+1)D\). Starting at
  the preceding index, sample every p steps where p is the
  cycle length of the preceding prefix, taking one for the
  empty prefix. It takes at most \(m+2\) such readings to
  repeat one of the \(m+1\) possible values at the singleton,
  with the same preceding state. If fewer readings remain,
  the charge already covers the rest.

These arguments also apply when the preceding index is M, with
no samples left to check. The total charge is at most
\(n(m+1)D\). If M is larger, the full rows repeat. Injectivity
of each wall step extends the cycle back to the start, and
determinism extends it through the final partial block, giving
\(q\le D\). Otherwise \(T<a+Md\), so a multiplier at most one
plus the total charge covers the whole interval.

## Check

On the [silent width-36 prefix](rank-alignment-orbits.md) with
32 laps and \(Y=P_{23}\) of period six, the left test retains
sites 4, 5, 6 and the right test retains 10, 11, 12. On each
side the first two are ambiguous, and the third reverses order.
Each phase has exactly three different retained tuples.
On the phase-zero grid at most one site rises above its own
minimum at a time. Both side periods are eighteen.

The [measurement](rank_wall.py) reads literal paths with
one-based ranks and both endpoint rows. The [tests](rank_wall_tests.py)
compare the two walls against every full sweep through width nine,
check the example and verify the period and cycle projection
bounds on small packed runs.

    python3 -m unittest rank_wall_tests
