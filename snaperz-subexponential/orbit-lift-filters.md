# Foreign collisions for reversible filters inside the erodible root sector

**Theorem.** Consider any q-state deterministic automaton reading
the binary Dyck encoding, with both letter transitions permutations.
Tables, start state and decoder can all depend on the even width n.
Put

    L=lcm(24,1,2,...,q),      n >= 3 L 8^q,
    b=L floor(n/(3 L 8^q)),   B=8^q b,       h=B/2.

The [algorithm](orbit_lift_filters.py) injects arbitrary b/4-2 bits
into distinct candidates at width n. Every candidate has exactly the
same automaton output state as the **same canonical anchor**
A^(-h) R_n. It also agrees with that anchor on all of the following.

* Erodibility, both root colors zero, staggered sector, and the
  separate indicator of equality to R_n, which is false.
* The first h physical cells, where h>=n/12, and at least b-1 final
  zero cells. In the Dyck encoding the first n-h bits and at least
  the final b bits coincide.
* Membership in the [sixteen-cell suspension](section-prefix-recognizer.md)
  and its exact next-section clock.

**At most one of all the candidates can be canonical.** Therefore
every filter accepting the anchor using these data accepts at least

    2^(b/4-2) - 1

foreign states. This is exponential at every fixed q. It strengthens
the [joint sector obstruction](joint-sector-filter-obstruction.md)
from counting possible survivors to proving actual false positives.
The previous survivor bound has a larger exponent and a wider range
of q. Both results permit the simultaneous side tests listed in
their respective statements.

In particular, exact canonical recognition on this promise by such
automata requires **Omega(log n) states** even with the stated extra
data. This is a restriction on one representation. No general lower
bound on counting time follows, and the proof leaves open singular
letter maps, position-dependent tables and general symbolic counting.

## 1. Keeping the reflection phase while adding arbitrary space

Use [eligible words and free packets](orbit-lift-packets.md). Recall
that an eligible z at width c is staggered, is fixed by the
root-anchored reflection K, and contacts zero on every rank in its
first c ordinary states. For c a multiple of four and any even
d>=c,

    (I^(c/2) R_d) || z is eligible,        I=A^(-1).        (1)

Indeed x=I^(c/2) R_d obeys K x=A^c x. By the
[inverse ramp](canonical-loop-markers.md) followed by the forward
root ramp it has no terminal contact until time c/2+d-1, which is
at least c. Until the preceding state the blocks therefore evolve
independently. At that first contact the final particle of x still
reaches site d-1 even if the singleton there absorbs particles
from z. All ranks of x have attained zero depth at that time,
since the isolated root ramp reaches the all-one state. The ranks
of z already have their witnesses, and both blocks are staggered.

For completeness, in the [K diagonal](reflection-bridge.md) a rank
i<=d of x is sampled at time c+d-i. The prefix agrees on that
rank at least through c/2+d-1+d-i by the one-rank propagation bound
in the packet proof. Thus the sample equals its site in K A^c x=x.
Rank d+j in z is sampled at c-j, still during independence, giving
its site in z with offset d. This proves (1).

The ramp formula in occupancy and binary notation is

    I^t R_d = U_t || R_(d-t),
    W(I^t R_d) = W(U_t) 1^(d-t) 0^(d-t),       0<=t<d,

where U_0 is empty and U_(t+1)=I(U_t || 1). In particular only the
short prefix depends on t when comparing ramps at two widths with
the same t.

## 2. Optional blocks whose permutation is independent of the gap

Let b_i=8^i b for 0<=i<=q, so b_q=B. Fix an arbitrary data string u
of b/4-2 bits. For each i<q pad it on the right with zeros to b_i/4-2
bits, and use it to form the free packet E_i of width 3b_i in the
[packet theorem](orbit-lift-packets.md).

Select any nonempty subsequence of indices in descending order from
q-1,...,0. Starting at upper width D=B, a selected index i emits

    I^(2 b_i) R_(D-4 b_i) || E_i,                           (2)

then sets D=b_i. Finish with R_D. The resulting word Z has width B.
Reading the construction backwards proves eligibility by induction.
The packet E_i first extends a width-b_i eligible suffix to width
4b_i. Since D>=8b_i, (1) then provides the first block in (2).

The effect of (2) on the automaton is the permutation P_i induced by

    W(U_(2 b_i)) W(E_i).

Indeed the omitted ramp powers of both letters have length D-6b_i,
a multiple of L. Every cycle of either permutation has length at
most q. The terminal R_D also acts trivially. This is why skipped
indices do not affect the action of any chosen block.

## 3. A short permutation argument

Any q permutations on q states admit a nonempty subsequence fixing
a supplied start state s, in the supplied order. Initially the set
of reachable states using subsequences is {s}. When the next
permutation P sends a reachable state to s we are done, appending
P to its witness. Otherwise P maps the current reachable set to
an equally large set missing s. Their union strictly increases.
There cannot be q strict increases.

Apply this argument to P_(q-1),...,P_0 with s the automaton output
on the anchor. For the returned subsequence set

    Y = (I^h R_(n-B)) || Z.

By (1) the candidate Y is eligible. The first block acts exactly
as the anchor because their binary ramp lengths differ by B.
Therefore the construction returns the automaton to s. The common
physical prefix is U_h and the common binary prefix contains
W(U_h) followed by n-3h ones. The final root of Z has width at
least b. These give the stated margins. In particular h>=96, so
the common prefix implies equality of both colors, suspension and
next-section clock. All these witnesses use polynomial work in
the output width. The code constructs only the packets needed by
the reachability test.

To recover the input data let i be the largest selected index.
The first ramp in Z contains a pile B-6b_i at site 2b_i.
If i<q-1 this pile exceeds B/2, since b_i<=B/64. It is then
unique, and its location gives i. If i=q-1 the prefix U_(2b_i)
has total mass B/4, the pile has mass B/4, and the rest has
total mass B/2. Thus the absence of a pile exceeding B/2 gives
i=q-1. Now read E_i from the fixed interval of Z with zero-based
indices B-4b_i through B-b_i-1. The packet injection recovers the
padded data and hence the input u.

Finally K Y=Y. The involution K sends A^t R_n to A^(-t) R_n,
so a canonical K-fixed word different from the root must be the
unique midpoint. This proves the foreign count without computing
that midpoint. The proof does not identify a possible exception
among the candidates. If the true midpoint bit is one, every
candidate is foreign because its terminal coordinate is zero.

## 4. Width and state bounds

The base satisfies b>=n/(6·8^q), proving h>=n/12. Also
L<=24·4^q. To see the latter, put J(q)=lcm(1,...,q).
For q>=2 let r=ceil(q/2). Each prime power in (r,q] contributes
its prime to the binomial coefficient binomial(q,r), by the
factorial valuation formula. There is at most one such power per
prime. Thus J(q) divides J(r) binomial(q,r). The coefficient is
at most 2^q for even q and 2^(q-1) for odd q, using the two
equal middle terms in the odd case. Induction gives J(q)<=4^q.
Consequently n>=72·32^q suffices to rule out exact recognition.

Run `python -m unittest test_orbit_lift_filters`. The tests include
all lists of q permutations through q=3 with every start state,
all sixteen distinct outputs at the first one-state width, ordinary
reflection and rank contact checks, and a four-state example using
two selected levels. The optional smaller-width search is allowed
to be inconclusive below the universal threshold.
