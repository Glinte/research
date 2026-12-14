# How often do both transfer marks vary on one component?

The [literal census](support_product_census.cpp) measures the scale
in the [product test](support-product.md) on inverse packed laps.
It finds a maximum of **11** without phases and **3** when the
record phase and scale share one budget, over 51 widths. These
are measurements of a sufficient condition. Computing them uses
the complete laps.

## Graph and scale

At each site \(1\le i<n\), number the [run records](support-repeat.md#what-the-two-pairs-know)
starting at one. Use the packed root as time zero. One record
covers z consecutive empty ticks followed by a maximal positive
run of length m. Count the initial zeros and omit any trailing
zeros. Read the following three fields.

* \(C=(z,m)\) is the common letter.
* \(A=b\) counts ticks of the run with positive left neighbor.
* \(B=\chi\) equals one if the run has more than one tick
  with empty right neighbor, using zero beyond the last site.

Subtracting one from A, as in the [counter](support_unmarked.py),
preserves all equality tests here.

For a positive integer q append the record index modulo q to C.
At \(q=1\) this changes nothing. Join t to \(u=t+d\), \(d>0\),
if the two C neighborhoods of inclusive radius \(Ld\) are
present in full and identical. There is no wrap. Require that
on **every connected component** at least one of A and B be
constant. Different components can use different coordinates.
In particular two changes on different edges of the same
component can make a scale fail.

Write \(L_i(q)\) for the least integer scale at least one
satisfying the test at site i. Report two width parameters,
with default one if there are no receiving sites.

\[
 L=\max_i L_i(1),\qquad
 K=\max_i\min_{q\ge1}\max(q,L_i(q)).
\]

The second expression allows each site to choose a modulus up
to the tested scale. Thus **K here is L in the counting theorem**.
The one-based indexing in this census shifts every phase by one
and leaves all equality tests unchanged. Although tagging the records forces d to
be a multiple of q, the radius is still \(Ld\) in **records**.

## Packed measurements

Test widths **1 through 46, 48, 50, 52, 56, 69**. Every width
omitted from this table has \(L=K=1\). Site i is the first site
attaining L, numbered from zero. The two one-based records t and
u differ in **both** marks and are connected at scale \(L-1\)
without phases. The final joining edge has shift d. The
witnesses need not be adjacent in the graph.

| Width | Period | i | t | u | d | L | K |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 225 | 13 | 35 | 36 | 1 | 2 | 2 |
| 29 | 11279 | 25 | 1302 | 1306 | 2 | 2 | 2 |
| 31 | 115318 | 20 | 11119 | 11197 | 1 | 2 | 2 |
| 33 | 36536 | 22 | 1479 | 1480 | 1 | 2 | 2 |
| 35 | 201661 | 25 | 5063 | 5065 | 2 | 3 | 3 |
| 37 | 386156 | 27 | 3266 | 3268 | 2 | 3 | 3 |
| 38 | 15964 | 27 | 1385 | 1386 | 1 | 2 | 2 |
| 39 | 705972 | 30 | 85125 | 85126 | 1 | 11 | 3 |
| 40 | 21606 | 27 | 655 | 656 | 1 | 2 | 2 |
| 41 | 382552 | 24 | 29259 | 29260 | 1 | 3 | 3 |
| 42 | 185444 | 19 | 10568 | 10569 | 1 | 2 | 2 |
| 43 | 2232314 | 27 | 105536 | 105537 | 1 | 6 | 3 |
| 45 | 729889 | 28 | 14670 | 14671 | 1 | 9 | 3 |
| 46 | 33812 | 28 | 4571 | 4572 | 1 | 2 | 2 |
| 50 | 439822 | 34 | 17918 | 17922 | 1 | 3 | 2 |
| 52 | 1527300 | 34 | 45376 | 45379 | 3 | 4 | 2 |
| 56 | 926640 | 19 | 76290 | 76291 | 1 | 2 | 2 |
| 69 | 1125011 | 34 | 103510 | 103514 | 1 | 3 | 2 |

At width 39, records 85114 through 85136 at site 30 have
\(C=(1,2)\) throughout. The mark words are
\(A=1^{11}\,2\,1^{11}\) and \(B=0^{12}\,1^{11}\).
At scale ten the two indicated adjacent records have matching
neighborhoods inside this block. They differ in both marks.
At scale eleven the two neighborhoods would require 24 records.
The rest of the scan supplies the upper bound. This example
also lies in the range of the [short-run rule](support-repeat.md).

Of 1,305 receiving sites, 1,115 have minimum budget one, 174
have minimum two and 16 have minimum three. Checking q through
three suffices for exact minima since none needs more. The
following separate check keeps the **same q everywhere**.

| q | Widths with some \(L_i(q)>1\) | Largest \(L_i(q)\) |
|---:|---:|---:|
| 1 | 18 | 11 |
| 2 | 13 | 5 |
| 3 | 7 | 4 |
| 4 | 6 | 3 |
| 5 | 2 | 2 |
| 6 | 3 | 2 |
| 7 | 0 | 1 |

In particular increasing q from five to six introduces conflicts.
The set of eligible shifts shrinks under **divisibility** of
moduli, with no such guarantee under ordinary numerical order.

## An exponential scale away from the packed orbit

Use the [silent extension](support-constant.md#certificate)
of period \(p=36k\) at its site 12. The common letter
\((1,5)\) is constant for \(N=6k=p/6\) records, with marks

\[
                    A=(242222)^k,\qquad B=(101101)^k.
\]

Without phases, at scale s the interior from record \(s+1\)
through \(N-s\) is connected by unit edges. Every other
record is isolated. The central two records have A constant.
The central four contain a position congruent to two modulo
six, where A is four and B is zero, and a position with A
two and B one. Indeed their residues are either \(2,3,4,5\)
or \(5,0,1,2\). Thus
\[
                        L_{12}(1)=p/12-1.
\]
The cited extension allows p exponential in the total width.
With \(q=3\), B is already constant on each residue class,
so \(L_{12}(3)=1\) even in this family. The example leaves the
growth of the packed parameters open.

## Computing the least scale

Use [exact dyadic block names](repeat_scale.h) and the
[edge reduction](rank-alignment-census.md#all-shifts-in-near-linear-time-per-rank).
For each maximal interval \([a,b)\) of period d with
\(b-a>3d\), use lower endpoints \(a+d\le t<b-2d\)
in zero-based indices. The edge from t to \(t+d\)
has last admissible scale
\[
               \left\lfloor \min(t-a,b-d-1-t)/d\right\rfloor.
\]
Keep only the first eligible shift per lower endpoint in
each dyadic range. The cited proof preserves the connected
components at every scale. One can omit a central C letter
if either coordinate is constant at all its occurrences,
since every component has a common central letter.

Insert retained edges in order of decreasing last scale. At
each component root store one index differing from the root
in A if there is one, and similarly for B. On merging two
components, a new difference either appears between the
roots or is inherited from an old witness. The first root
with both witnesses proves failure at the current scale s.
It gives two vertices differing in both coordinates, either
the root and one witness or the two witnesses themselves.
All higher scales passed, so return \(s+1\). If none failed
return one. With N records the scan costs
\(O(N\log^2(2+N))\) word operations per site after extracting
the records, and \(O(N\log(2+N))\) extra words. The saved
support columns use \((n+1)p\) bytes before capacity rounding.

## Reproduction

The first command after compilation prints width, period,
site, scale, two witness indices and the final shift. Zeroes
denote absent witnesses. The optional site mode prints a line
per receiving site. The caps are width 255 and period 3,000,000.

    g++ -O3 -std=c++17 support_product_census.cpp -o /tmp/support-census
    /tmp/support-census $(seq 1 46) 48 50 52 56 69
    /tmp/support-census --phase 7 $(seq 1 46) 48 50 52 56 69
    python3 -m unittest test_support_product_census

For the independent budget column run the following Python
after compiling.

    import subprocess
    widths = [*range(1, 47), 48, 50, 52, 56, 69]
    costs = {}
    for q in (1, 2, 3):
        rows = subprocess.check_output(
            ['/tmp/support-census', '--phase', str(q), '--sites',
             *map(str, widths)], text=True)
        for row in rows.splitlines():
            n, p, i, scale, *_ = map(int, row.split())
            costs[n, i] = min(costs.get((n, i), 4), max(q, scale))
    assert max(costs.values()) <= 3
    for n in widths:
        print(n, max((costs[n, i] for i in range(1, n)), default=1))

The [tests](test_support_product_census.py) build the graph
by slicing every pair of neighborhoods on small inputs.
They check all triples of binary words of length five,
perturbed repetitions, the nonpacked family, and every site
on packed laps through width 20. A separate ordinary sweep
reproduces the width-39 block in reverse.
