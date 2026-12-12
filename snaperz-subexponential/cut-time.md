# A change of time at every cut, with either slope

Let S_i(x) be the mass in the first i cells, using i=1,...,n-1.
Take any integer times d_i and make a word T_d x of the same mass M
by prescribing

    S_i(T_d x) = S_i(A^d_i x).                               (1)

**Theorem.** This is a permutation on every mass shell if and only
if |d_(i+1)-d_i|<=1 everywhere. Under this condition it also
permutes the Catalan states when M=n. If the first offset is zero,
T_d fixes the packed root. The [constructor](cut_time.py) and
its inverse use O(n²) ordinary pair gates for these anchored profiles.

In the [fixed-order conjugacy](gate-history-retiming.md) offsets
decrease by zero or one at each edge. Here they are free to rise as
well. No assertion that the resulting dynamics always use a fixed
ordering of one gate per cut is needed. The change of time allows
exact counting at many individually specified spacetime contacts.
It preserves the hard canonical period.

## 1. Raise one cut of a minimum plateau

At sweep time t let X_i=S_i(A^t x), and use primes for time t+1.
Take the fixed boundaries X_0=0 and X_n=M. When gate i acts the
mass at its left site is a=X_i-X'_(i-1). The ordinary rule gives

    X'_i = X_i          if a=0,
           X_(i+1)      if a=1,
           X_i-1        if a>=2.                              (2)

The right neighbor X_(i+1) **may be replaced by X'_(i+1)**. The
only case that reads it is a pull. Then the gate leaves the next
cell zero, so its own gate has zero left input and is inert.

Now take the leftmost proper cut i with minimum d_i=t. Its left
neighbor, if proper, has time t+1. The right neighbor has time t
or t+1. By (2), a single gate i on the sampled word implements an
increase of d_i by one. This preserves the slope bound. The gate
input is legal, since its left mass a is the actual swept carry
and X'_(i+1)>=X_i. The latter follows since the effective mass
at gate i+1 is X_(i+1)-X'_i. For it to lower X_(i+1) past X_i
would require X_(i+1)=X_i and X'_i<=X_i-2, contradicting (2).
This also proves nonnegativity in (1). For decreasing slope use
X'_i<=X_(i+1), immediate from (2). Equal times are automatic.

Stop at the flat profile of height h=max d_i. Within each level t
the selected gates simply run left to right on the cuts d_i<=t.
This is a product of isolated ordinary sweeps on disjoint intervals.
The entire product transforms T_d x to A^h x. Each gate is a
permutation both on the shell and on Catalan words, proving the
bijection. The number of selected gates is sum_i(h-d_i). We also
charge |h| complete sweeps. Thus large common shifts still cost
literal work. At n=1 take the empty transformation.

For necessity on every shell suppose d_(i+1)-d_i=k>=2. Prescribe
a pile k+1 at the i-th cell at time d_i, with zeros elsewhere.
At time d_(i+1) some mass lies beyond cell i+1, as the head emits
one unit per sweep and positive cells remain positive when they
receive a unit. The sampled sums decrease. In the other direction
let d_i-d_(i+1)=k>=2. At time d_(i+1) use cells i through i+2
equal to (2,0,k+1) surrounded by zeros. Two sweeps produce a single
pile k+3 at i. After k-2 further sweeps its mass is still greater
than two. Again the sampled sums decrease. These examples use
invertibility on their fixed shells to place the prescribed phase.

## 2. Simultaneous counting at separated cuts

Prescribe any number of triples (i,t,s) requiring S_i(A^t x)=s
on an unknown Catalan x. Suppose any two samples satisfy

    |t-t'| <= |i-i'|.                                        (3)

Merge exact duplicates and return zero on inconsistent masses at
one point. Sort by cut, interpolate the times with increments
-1,0,1, and extend constantly outside the sampled range. By the
theorem it suffices to count static bridges between the consecutive
(i,s), including the boundaries (0,0),(n,n). For a bridge of width
l and mass m starting at height b=s-i, use

    binom(l+m-1,l-1) - binom(l+m-1,l-2-b).

A negative lower entry means zero. Require nonnegative mass and
nonnegative heights at both ends. Indeed the binary path made
from blocks 1^a 0 ends in a fixed zero. Delete it and count the
unconstrained paths. Reflecting the path up through the first
visit to -1 sends bad paths to paths starting at -b-2 with the
same endpoint, giving the second binomial term. Multiply the
counts since these are independent choices in the sampled word.

For example, simultaneous balanced-prefix constraints give a
product of Catalan numbers of the width differences, regardless
of the admitted times. The exact count takes polynomial bit work
in n and the sample encoding including binary times, even for
an enormous common shift. No large power is used in this count.
The construction of a specified trajectory with those observations
can still require applying a common global power.

## 3. Orbit consequences and checks

Conjugating A by any such T_d retains the canonical counting
instance if d_1=0. Indeed S_1=n forces the unique root, and the
last-cell trace in the new coordinates is shifted by d_(n-1).
At every phase all contacts at the specified time offsets are
read together on one Catalan state. Requiring all proper cuts
balanced with such offsets selects exactly one initial state
T_d^(-1) O_n, computable quadratically when anchored. That state
need not be canonical. At n=4 the offsets (0,0,1) select
(1,1,2,0), outside the six-cycle of the root.

Run `python -m unittest test_cut_time` for direct checks on every
anchored profile through width seven, arbitrary shells, the steep
counterexamples, and sampled bridge counts against complete small
enumerations.
