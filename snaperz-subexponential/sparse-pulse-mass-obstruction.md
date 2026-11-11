# Mass bounds sparse modular descriptions even when their clocks are huge

The large-clock escape left by the [interval-period bound](interval-clock-obstruction.md)
does not work for the full single-residue pulse interface when local
dependency is sublinear. This is a representation theorem; no exponential
lower bound on the actual canonical period is assumed.

**Theorem.** Suppose the p_n distinct states of a canonical lap are given
by separate coordinate functions with q fixed time cut points. After
restricting to any interval between the cuts, each coordinate is an
arbitrary function of at most k single-residue predicates

```
[t = r mod m],
```

where moduli and residues can be arbitrarily large. For 1<=k<=n,

```
log p_n <= log(q+1)
           + O(log(n+1) + sqrt(n k log(2+n/k))).
```

For k=0, p_n<=q+1. Consequently q=exp(o(n)) and k=o(n) imply
p_n=exp(o(n)), regardless of the common clock period.

Thus the exact modular checker's sufficient parameter regime cannot
bypass an exponentially long canonical lap: any such representation
would already prove that literal simulation is subexponential. This is
stronger than a constructor lower bound, because the coordinate decoders
are granted for free. It does not exclude scalar counting, dense modular
interval tests, arbitrary arithmetic functions of time, or other word
representations.

Equivalently, along any lengths with log p_n=Omega(n), a description
with q=exp(o(n)) must have k=Omega(n). The complete truth-pattern checker
would then have exponential local enumeration cost. This is a conditional
statement about long periods, not an assertion that those periods occur.

## 1. Work on one interval and count exceptional coordinates

Let I be an interval of T consecutive integer times on which all ordinary
time comparisons have been resolved. Let coordinate i use k_i distinct
pulse predicates and put K=sum_i k_i. Pulse occurrences are counted per
coordinate: sharing one test among several coordinates does not remove
its potential influence on all of them.

Assume all rows x(t) are nonnegative integer vectors of width n and mass
at most n, and the T rows are distinct. These assumptions hold for any
interval of a primitive canonical lap. Catalan inequalities and the gate
rule are not otherwise needed in this proof.

Choose any positive integer threshold B. Call predicates with modulus
at most B small. Their combined period L_B divides lcm(1,...,B), so

```
log L_B = O(B).
```

The elementary binomial proof in the [interval-clock note](interval-clock-obstruction.md)
gives log_2 L_B<4B. Define y_i(t) by evaluating the same coordinate
function with every large-modulus predicate forced false. The vector
y(t) is periodic with period L_B. It need not have mass n or satisfy
the Catalan inequalities.

If x_i(t)!=y_i(t), at least one large predicate used by coordinate i
must be true. Each such predicate occurs at most T/B+1 times in I.
Therefore the total number of differing coordinate/time pairs is at most

```
sum_(t in I) #{i : x_i(t)!=y_i(t)} <= K(T/B+1).
```

If T>=B, this is at most 2KT/B. Put

```
d = min(n, ceil(4K/B)).
```

At least half the times differ from their periodic reference vector in
at most d coordinates. For d<n, the number having more than d differences
is bounded by the total differences divided by d+1, which is less than
T/2. For d=n the statement is automatic. No independence between tests
or coordinates is assumed.

## 2. Total mass bounds the exceptional values

Fix a small-clock phase, hence a reference vector y. If x differs from y
in a chosen set S of j coordinates, all other coordinates are fixed.
The entries x_S are nonnegative and have total at most n. There are at
most binomial(n+j,j) possibilities for them, by stars and bars. Hence the
number of distinct mass-at-most-n rows within d coordinate differences
of y is at most

```
V(n,d) = sum_(j=0)^d binomial(n,j) binomial(n+j,j).
```

This bound is valid even when y itself has the wrong mass. Counting some
rows more than once only enlarges the bound. Since at least T/2 distinct
rows lie in these small neighborhoods over L_B possible reference phases,

```
T <= 2 L_B V(n,d)                    if T>=B.
```

For every T, including T<B, we therefore have the exact uniform bound

```
T <= max(B, 2 lcm(1,...,B) V(n,min(n,ceil(4K/B)))).       (1)
```

The mass constraint matters. Bounding each exceptional coordinate by n
independently would lose the dependence on the fraction d/n that makes
the final sublinear-dependency theorem work.

## 3. Optimize the threshold

For 1<=d<=n,

```
log V(n,d) <= log(d+1) + 2d log(2e n/d).
```

This follows by bounding each binomial coefficient by (e N/j)^j and
using that j log(2e n/j) increases for 0<=j<=n. For 1<=K<=n^2 choose
B of order sqrt(K log(2+n^2/K)). Equation (1) then gives

```
log T = O(log(n+1) + sqrt(K log(2+n^2/K))).              (2)
```

The ceiling in d contributes only O(log(n+1)). To check the main term,
write H=log(2+n^2/K). Then d=O(K/B+1), and
log(e n B/K)=O(H), giving d log(2e n/d)=O(sqrt(KH)+log(n+1)).
For K comparable to n^2, d may be capped at n; the resulting O(n)
bound is consistent with (2).

On each interval K<=nk. The function K log(2+n^2/K) is increasing for
positive K, so (2) is at most the stated bound with K=nk. There are at
most q+1 intervals. Summing their lengths proves the theorem.

For k/n tending to zero,

```
sqrt(n k log(2+n/k))/n
    = sqrt((k/n) log(2+n/k)) -> 0.
```

The qualitative conclusion has an even simpler threshold choice:
B=ceil(sqrt(nk)) gives B=o(n) and d=O(sqrt(nk))=o(n) whenever
1<=k=o(n). Then log V(n,d)=O(d log(1+n/d))=o(n) and log L_B=o(n).
Thus the subexponential conclusion does not depend on optimizing B.

## 4. Application to the complete certificate interface

The exact checker uses the union of pulses in each local gate equation.
Its maximum local dependency k bounds each coordinate's dependency on
each refined interval as well. If necessary split off the final time
p_n-1, which the checker handles by direct evaluation; this adds one cut
and one singleton interval. The count q remains at most a polynomial in
the supplied decision-program size g.

Therefore every successful certificate family with g=exp(o(n)) and
checker dependency k=o(n) already implies p_n=exp(o(n)). This closes the
large-modulus escape **within the single-residue pulse interface**.
It does not contradict the checker's conditional running-time theorem.
Rather, it shows that its sufficient regime is also a short-period regime.

There is a useful change in proof strategy: an existence theorem for
these small descriptions would suffice to prove a subexponential bound
on p_n. One would then run literal simulation and would not need to find
the descriptions efficiently. No such canonical existence theorem is
currently established.
Literal simulation can accumulate the terminal-visit parity along with
the period, so this existence implication supplies the complete physical
pulse count in subexponential time, not just a period bound, if its
representation hypothesis is eventually proved.

## 5. A sharper finite filter

For supplied predicates on a concrete interval, count the actual large
pulse incidences using floor divisions, including their per-coordinate
multiplicities. Let this count be E_B, and let L_B now be the actual lcm
of the supplied small moduli. For every 0<=d<=n, the number of distinct
mass-at-most-n rows is at most

```
floor(E_B/(d+1)) + L_B V(n,d).                          (3)
```

The first term bounds times with more than d exceptional coordinates;
the second bounds all remaining possible rows. Thus a candidate interval
longer than (3) cannot belong to a primitive lap. This is an exact necessary
filter, not an acceptance test. For d=0 and no large pulses it recovers
the earlier common-period bound.

The ingredients change only when B crosses a supplied modulus. Checking
these thresholds and d=0,...,n costs polynomial work in the supplied pulse
list and integer sizes. It does not enumerate a common-period table or
all Boolean truth patterns. A cap must be reported as inconclusive.

## 6. Scope boundary: dense clock predicates evade the theorem

For r bits, take n=2r and T=2^r. Let b_j(t) be binary digit j of t and
form the Catalan rows

```
x(t) = (2-b_0(t), b_0(t), ..., 2-b_(r-1)(t), b_(r-1)(t)).
```

All T rows are distinct and have mass n. Each coordinate depends on only
one dense modular interval test, t mod 2^(j+1) >= 2^j. Thus the theorem
would be false if arbitrary modular interval predicates were substituted
at unit cost for single-residue pulses. These are valid state sequences,
not claimed Snaperz trajectories.

Expressing those dense tests by their individual accepted residues uses
2(2^r-1) per-coordinate pulse occurrences, far outside K=o(n^2). More
generally, a predicate supported on s residues can be treated as s pulses;
the theorem uses that weighted support cost. Complements can be normalized
by choosing the smaller side as the exceptional event.

Dense arithmetic decoders and binary clock digits remain outside this
obstruction, as do arbitrary scalar counting methods. Their verification
and canonical construction require separate arguments.

Weighted return-map descriptions also remain outside the physical-time
conclusion. Applying this argument to successive section states can bound
the number of section visits, but not the sum of possibly large return
gaps. A separate gap-construction and gap-counting theorem would be needed.

## 7. Exact implementation and audits

[sparse_pulse_mass_obstruction.py](sparse_pulse_mass_obstruction.py) computes
both the universal injective-interval bound (1) and the profile-specific
distinct-row bound (3). It keeps their meanings separate: (1) does not
bound all distinct rows seen over an arbitrarily long noninjective word.
It enumerates thresholds and exception radii, never the time interval.
Budget outcomes carry no accepted bound.

The [audit](sparse_pulse_mass_audit.py) and
[saved results](results/sparse-pulse-mass-obstruction.json) include:

* Huge-clock candidates with a unique root head and valid Catalan rows.
  Their root-expansion prefix is followed by the two-pulse construction
  from the flow-grammar obstruction. The previous common-period filter
  passes because the active lcm equals the suffix length. The new mass
  filter excludes them, including the case n=132 with clocks 2^64 and
  2^64+1. No complete canonical lap is used to build these candidates.
* Injective Catalan state words that record every residue of several
  clocks in pairs (2-b,b). Their period is the clocks' lcm and each
  coordinate uses one pulse. The filter accepts them as not excluded,
  as it must. At width 762 their period is 32,589,158,477,190,044,730.
  These are state words, not claimed Snaperz trajectories.
* Actual small canonical pulse descriptions at widths 2,3,4, all of
  which survive the necessary filter.
* Exact integer evaluations of (1), explicitly labelled as conditional
  representation bounds rather than computed canonical periods.
  With one pulse per coordinate, the per-interval upper bound has at
  most 1,357 bits at width 4,096 and 27,577 bits at width 1,048,576.
* Dense binary-clock state words demonstrating why modular interval
  predicates cannot be assigned the same unit cost as single-residue
  pulses.

Five tests check the exceptional-state capacity against literal bounded-
mass vectors, arbitrary correlated pulse decoders, injective clock-product
words, huge common periods, duplicate predicates, and budget outcomes.
The related suite has 75 passing tests. The proof, rather than these
finite checks, supplies the all-n result.
