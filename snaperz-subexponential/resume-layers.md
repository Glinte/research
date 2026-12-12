# Resume a half-lap search after a long skip

Given a certified checkpoint x=A^s R_n at a known phase s>=0,
one can resume the [alternating layers](facilitated-sweep.md)
at layer 2s. Let j>2s be the first idle layer found and let
h=j-2s be the number of layers actually scanned. Then

    p_n divides j,    h <= p_n,    j/p_n <= floor(j/h).     (1)

Test divisibility of j by all integers 2 through floor(j/h).
If all tests fail then p_n=j. In particular j>4s suffices and
no test is needed in that case. The even midpoint bit is read
on the idle layer as usual. An inconclusive arithmetic test does
not certify a shorter period.

This can use even a checkpoint reached *after* the unknown midpoint.
If the arithmetic test is insufficient, the next pair of consecutive
idle layers gives the exact difference p_n. For general inputs the
division loop itself can be long. It costs O(j/h) divisions of
O(log j)-bit integers in the worst case.

## Proof

Use the rank offsets to form the retimed image of x, costing at
most n ordinary sweeps. The intertwining identity and root fixing
put this state at layer 2s of the alternating path. In this path
every layer index divisible by p_n is idle and these are all idle
indices. Indeed the graph of the two involutions on the component
of the root is a path with reflecting ends, allowing a one-point
path. More directly, idleness at i forces retracing to the root at
layer 2i, so p_n divides i. Idleness at p_n and the return after 2p_n
layers imply idleness at every odd and even multiple respectively.
Thus j is the least multiple strictly after 2s and (1) follows.

For any k in 1,...,n the search can also certify whether the last k
cells are empty over the whole half-interval

    s+1,...,floor(j/2).

The rightmost particle has offset zero, so the exact test at even
layers in the [parity encoding](parity-layers.md) is whether any
of the k bits ending at index 2n-2 in the decoded word are set.
When they are all clear throughout, the last k cells are empty on
the longer interval s+1,...,j-s-1 as well. The last-particle
reflection gives equality of the positions at u and -u, and j
is a period. This last assertion needs no proof of primitivity.

[Code](resume_layers.py). The scan uses O(n) bit operations per
layer plus arithmetic on its counter. A constructor for the
checkpoint and its phase must be paid for separately. Run
`python -m unittest test_resume_layers` for the retiming on all
Catalan states through width nine and the restart, interval and
primitivity checks at every canonical phase through width sixteen.
