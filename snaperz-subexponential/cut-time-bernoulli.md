# Independent bits through a fixed or adaptive cut

Take the [binary rule Q](cut-time-current.md) on the whole integer
line. Start with independent bits w_i having probability q of one,
0<=q<1. Use u_i(t) for the complement of the current at bond i
at time t. With the cut held at j, the entire sequence

    u_j(0), u_j(1), ...

is independent Bernoulli(q), independent also of the initial half
w_i for i<=j. There is a version allowing the cut to move. For
q<1/2 the doubly infinite sequence is a measurable encoding with
measurable inverse, so Q is isomorphic to the Bernoulli shift.
The [critical argument](cut-time-critical.md) extends the isomorphism
to q=1/2.

Here the time map is in a frame translating one site per step.
The statement about Q does not imply positive temporal entropy of
the original fixed-cell Snaperz map. In particular the latter has
[zero entropy at the critical geometric law](critical-records.md).

## 1. One row and its inverse

The update in bits w, with primes denoting the next row, is

    u_i = w_(i+1) if w_i=0,    u_i = u_(i+1) if w_i=1,
    w'_i = w_i + u_i - u_(i-1).

u_i looks up the bit just after the first zero on or to the right
of i, so is defined almost surely and Bernoulli(q) independent of
the half through i. The equations say that (u_(i-1), w'_i) is

    (w_i,u_i) if w_(i-1)=0,
    (u_i,w_i) if w_(i-1)=1.                                  (1)

For any r>j, start with the half through r and u_r, then descend
to j+1. The input pair in (1) is independent Bernoulli(q) even
given the left half through i-1 and all the outputs already set
aside. Its ordering depends only on that half. Induction therefore
gives independent Bernoulli(q) on

    u_j, w'_(j+1), ..., w'_r,

independent of the old half through j. Let r increase. In particular
the whole row has the same product law at the next time. The new
left half through j is determined by the old one and u_j.

The old row is recovered almost surely. Sweep left to right with
state (w_(i-1),u_(i-1))=(l,c), reading b=w'_i. By (1) the new
state (w_i,u_i) is (c,b) when l=0 and (b,c) otherwise. Three
successive inputs zero set the state to (0,0) from every initial
state. Such resets occur infinitely often to the left almost
surely. Thus Q has two-sided trajectories up to a null set. All
the statements hold simultaneously for all integer sites and times.

## 2. Adaptive paths

Begin at site j and time zero with the entire initial left half
through j exposed. At any step, before reading another bit, choose
one of two moves using only the information already exposed.

* **Advance time** by one and observe u_j of the old row. Compute
  the new left half through j using (1).
* **Advance the cut** by one to the right at the same time and
  expose w_(j+1) there.

Each new observed bit is an independent Bernoulli(q) bit and the
unexposed right half retains its product law given the information
so far. For time moves this is section 1, and for spatial moves
it follows by independence. This proves the fixed-cut statement.
It also proves that the future u_j from time t is independent of
the entire past of the left half through j, including that half
at time t, and all u_j before t. Indeed every finite earlier
time horizon works by starting the construction then.

There is a useful exact estimate on propagation of uncertainty.
Suppose one knows the initial right half starting **at** a, with
no information about the rest. After one step all sites strictly
to the right of a are known from (1). Site a itself is also known
if w_a=u_a, since both choices for its left control give the same
output. Keep the known half in this way, dropping its first site
only on a mismatch. Write a(t) for the first retained site.

For q=1/2 the increments a(t+1)-a(t) are independent fair bits.
To see this, use the adaptive path starting at a, advance time by
one and then advance the cut if the symbol just seen differs from
the old bit there. That old bit belongs to the exposed information
in this proof. The actual computation of the retained right half
needs no unknown bit from the left. Consequently a(T)-a is exactly
binomial(T,1/2). At general q every conditional chance to drop a
site lies between min(q,1-q) and max(q,1-q).

## 3. Inversion below one half

Integrate the spatial increments 2w_i-1. With q<1/2 the walk
tends to positive infinity to the left and negative infinity to
the right. Strict descending records divide it into finite packets
P(x)=W(x)0. They evolve independently by I with boundaries moving
to the left, exactly as on [finite rings](cut-time-current.md).
Any inverse step also respects this partition almost surely, by
stationarity and the forward statement. Thus the corresponding
two-sided current sequence consists of complete temporal packets
as in equation (3) there. Their boundaries are again intrinsic
strict descending records.

A temporal packet P(y) beginning at time t recovers the spatial
packet at time zero starting at site t+1 as

    P(A^(t+1) K^(-1)y).

Here K is the packet transform in that proof and negative powers
use I. Every site is recovered from a finite random piece of the
observation, with record locations defined measurably using the
entire past. The encoding intertwines Q with the time shift by
definition. In particular the metric entropy of Q is the binary
entropy of q in this range.

## 4. Finite checks

In [the finite code](cut_time_bernoulli.py) a rectangle has
arbitrary independent input bits on the initial row and right
edge. The left control is allowed to be a function of earlier
left outputs. Section 1 shows that its final row and left outputs
jointly have the same product law. In particular this is a
weight-preserving permutation of all the input bits for every
fixed rectangle and control policy.

Run `python -m unittest test_cut_time_bernoulli`. The finite checks
cover the permutation for a past-dependent control, all possible
frontier increments through seven time steps, inversion on small
rings with resets and two separator properties used at criticality.
