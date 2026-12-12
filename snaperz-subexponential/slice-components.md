# Components obtained by separating the sweep from the cut move

In [last-prime coordinates](prime-slices.md) the ordinary sweep, after
a change of phase of the right word, is B=T Q. Here Q sweeps both
words independently and T moves the cut. Allow Q and T to be executed
separately. Their components admit a complete classification.

**Theorem.** Two pairs (u,v) and (a,b) of total width N=n-1 are in
the same component precisely when the longest permanently silent
balanced prefixes of u and a belong to the same ordinary cycle.
Include the empty fixed point as a silent cycle.

In particular the root component has exactly

    sum_(i=0)..N |E_i| Catalan(N-i)

states, with E_i the erodible states of width i. Even its bottom slice
has Catalan(N) states. This rules out a subexponential construction by
explicitly exploring the component of the two factors, or by enumerating
the smallest common invariant restriction containing the root. The
scheduled permutation B can have many orbits within one component.

## Two bottom slices with an independent clock

The following refinement of [joint transitivity](recursive-invariant-obstruction.md)
handles synchronization with a silent cycle of arbitrary period h.
Write C(y)=(1)||y. On C_k with k>=1, allow moves A of signed duration
one and F of duration x_0+1 at x, where F is the leading-one return
with the first one removed. Inverse moves subtract the duration of
the corresponding forward move. Any two states can be connected by
a walk of **any prescribed integer duration**.

At width one the A loop suffices. For the induction each word reaches
a leading one after x_0-1 ordinary steps. Inside that section the
two identities

    A^(y_0+1) C(y) = C(F y),
    A^(-1) F C(y) = C(A y)

lift both moves with their precise signed durations. The second lift
takes 2-1=1. The identities follow by the head gate calculation in
the joint-transitivity proof. Apply induction between the two section
points, accounting for the initial and final walks. This proves the
claim, with no bound assumed on the number of moves.

Take the disjoint union of C_r and C_(r-1), r>=1. Allow one ordinary
step on either side at duration one and a free switch C(y) <-> y.
This graph stays connected when every vertex has an extra clock modulo
h, advancing by the specified durations. Indeed for r>=2 one can
perform A directly on the smaller side and F by switching to the larger
side, running to the next leading one and switching back. The signed
duration result applies, and every larger state reaches this interface.
At r=1 both sides are singletons with unit loops. Signed walks suffice
because all original moves and the lifted moves on a finite clock are
permutations.

## Classification

A silent prefix has terminal zero at every ordinary phase. The longest
such balanced prefix is the [erasure core](eroding-prefix-invariant.md).
An ordinary sweep advances it by its own sweep and preserves its width.
Adding or removing a final singleton also preserves it. Thus the cycle
label of the core of u is invariant under Q and T.

The single permutation T cycles the possible marked cuts within each
run of consecutive balanced cuts of u||v. From each cut except the
least it moves down one, and from the least it jumps to the greatest.
Consequently one can perform either adjacent singleton transfer whenever
it is available by taking a suitable power of T.

Fix a silent cycle of width s and period h. Write u=c||d with c on that
cycle. The core is exactly c if and only if d is erodible, since a
silent prefix sweeps independently of the remaining suffix and every
longer balanced prefix would extend it by a silent prefix of d.
With Q followed by a transfer whenever the swept d ends in one, one
can therefore erode all of d. The resulting pairs (c,v) have |v|=N-s=r.
When r=0, Q connects them all. For r>=1 use only these pairs and those
of the form (c||(1),w). The allowed moves include a free adjacent
switch and a simultaneous sweep on the core and the right word, since
the isolated left singleton is fixed. These are exactly the two bottom
slices with the independent h-clock just analyzed. This connects all
pairs with the same core cycle, proving the theorem.

The component for this cycle has size

    h sum_(i=0)..r |E_i| Catalan(r-i).

The root has empty left core. For example at n=11 its component has
38,999 states and the full domain has 58,786. In fact Q and B also
generate these same components since T=B Q^(-1). An exact common
autonomous transition table on the root component retaining a singleton
root indicator must be injective there. Every word in the two generators
and their inverses maps whole fibers bijectively to whole fibers, so
transitivity makes all fibers as small as the root fiber. This conclusion
applies to explicit tables, independently of the cycle length. It imposes
no lower bound on algorithms using just the scheduled moves or computing
aggregates implicitly.

Run `python -m unittest test_slice_components`. The [checks](slice_components.py)
compare the actual two-generator components with their predicted labels
and sizes through n=10, and test the independent clock through r=8 for
seven moduli, including noncoprime periods.
