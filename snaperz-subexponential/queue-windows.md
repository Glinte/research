# A uniform 64-cell erasure window for every left context

Let O_m=1^m and let z be **any** Catalan word, including the empty
word. Put K=10775540. There exist j in 0,...,63 and a pair (t,V)
from the following table such that simultaneously for every r>=0,

    G^t(z || O_(K+r)) = G^t(z || O_K) || V^floor((j+r)/64).     (1)

| Branch | t | First cell of V | Sufficient K on branch |
| :--- | ---: | ---: | ---: |
| 0  | 246317 | 16 | 7878420 |
| 10 | 142383 | 22 | 4548340 |
| 11 | 336991 | 6 | 10775540 |

The three complete tiles V are the d=64 rows of the
[certificate](results/queue-windows.json). Each has length 64. The
phase j and branch can depend on z and K. The assertion holds for any
larger K with phase advanced by the increment modulo 64. It even
holds for the **additional** word beyond the left context when its
queue is driven by an arbitrary binary stream.

Thus after at most one incomplete block the erasure times are
constant on blocks of 64. Indeed K>t so the common endpoint on each
block is nonempty. This includes infinite times for nonerodible
prefixes. The [all-one certificate](erasure-window.md) gives the much
smaller start 5376 with j=0 for z empty. Here there is no restriction
on z and no presumption that the three bounds are sharp.

## A power identity on whole streams

Use the [queue cycle tree](queue-cycles.md) for singleton insertion
P. At a node of depth t with d cyclic words c_0,...,c_(d-1), suppose
the final queues are empty except for q_(d-1)=V. Then for an arbitrary
continuation w and any r>=0, write j+r=ad+b, 0<=b<d. We have

    P^r(c_j || w) = c_b || Q_(V^a)(w).                         (2)

Indeed a single application runs the first t bits, landing at the
specified queue. The remainder goes through unchanged except when
the index wraps, when it goes through Q_V. Compose these operations
and use the queue concatenation identity. Empty queues stay empty
under either input, so this exact reduction applies also to much
longer continuations without knowing the subsequent cycle tree.

Now drive P first K times with the deletion stream of z. By the
cycle tree, follow the eventual cycle of its prefixes at each depth.
The [traversal](queue_windows.cpp) checks that **every** path
reaches a depth from the table with the required one nonempty queue
at d=64. The transient bound along each path is the sum of d at
parent levels with a constant final-bit map. Taking the maximum gives
K, so the first t bits are already c_j for some j. The next r queues
in the spatial cascade leave exactly a copies of V after t ticks.
Together with the driven composition law this proves (1).

In particular, once this prefix is known, (2) evaluates the rest
of arbitrarily many insertions by one division and a repeated-tile
queue query. The work to find the prefix is finite and independent of
z's width if its input stream is supplied. For explicit z it can be
obtained by t literal erasure sweeps of z||O_K and the oriented cycle
labels from the same lifts. The potentially long query on V^a remains
to be evaluated for the rest of the stream.

## Exhaustive certificate

Each visit uses a flat array of d cells and d queue lengths. Run a
sweep from both incoming bits, queue by queue, carrying the emitted
bit to the next queue. A constant lap gives one successor, an identity
gives two, and a flip doubles the width. The constructor keeps both
children at every split and stops a path only after verifying that all
64 cells are in queue 63. It uses 41872113 ordinary pair gates. The
resulting splits are at depths 303 and 60605. A label 0 or 1 records
the initial bit of the retained pass at the split, not a phase guess.

The same calculation completes the [ring all-one basin](ring-spatial-basin.md)
through width 32. By the queue-cycle bijection, each visited vertex
of period d represents one rotation class of primitive spatial period
d. A larger period never decreases in the reverse tree, so no class
of period at most 32 is missed.

| Primitive period | Classes | Largest first all-one time |
| ---: | ---: | ---: |
| 1 | 1 | 0 |
| 2 | 1 | 1 |
| 4 | 4 | 5 |
| 8 | 10 | 15 |
| 16 | 756 | 623 |
| 32 | 663754 | 336925 |

Thus **21252323** labelled 32-cell states reach all ones. This also
gives a membership test for inputs of any width with dyadic part
dividing 32. First reject primitive spatial period not dividing 32.
Then run at most 336925 steps on at most 32 cells. The test for
the all-one basin does not decide the forced ordinary orbit problem.

Reproduce with

    g++ -std=c++17 -O3 queue_windows.cpp -o /tmp/snaperz-windows
    /tmp/snaperz-windows
    python -m unittest test_queue_cycles test_queue_windows

The tests use the separate ring catalogue through 16, check the tree
against the Python queue implementation through 1000 bits, test (2)
on arbitrary continuations, check (1) at smaller scales, and compare
the first 64-cell tile to the independent all-one calculation.
