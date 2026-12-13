# Erasing positive piles and resolving the controlled distance by site

Use the ordinary unit-threshold position rule F. On occupancies it
is the **decreasing** forward gate sweep B. Its inverse C uses the
inverse gates in increasing site order. Define a different eroder D
on occupancies of any mass. Sweep C and, if the final occupancy is
positive, remove that whole site and emit its mass as one packet.

This gives three related observations.

* The [shortest controlled distance](pulse-lift-reverse.md) g from
  the packed position word is a sum of nonnegative contributions
  from individual site levels. Except for level one each contribution
  depends only on the prefix strictly to the left of the level.
* This resolves the lifted clock of the [increasing-rank counter](pulse-lift-jumps.md)
  into weights carried at the individual levels crossed by a falling
  last particle. The weights on the packed return are the usual
  all-one erasure increments.
* A first hit of site b by any particle under F, starting strictly
  below it, is equivalent to a **first packet** from width b+1 at
  the original mass. The two endpoints are interconvertible. This
  covers the smaller waits in the counter. Even with this conversion
  the first packet can be a long wait.

The [reference implementation](../../../pulse_lift_packets.py) works by
literal sweeps, including all changes of coordinates.

## 1. A monotone statistic on arbitrary erasing prefixes

Let d(u) be the last entry of C u and take zero for the empty word.
Use [c] here for the one-site word (c) when c>0 and the empty word
when c=0. The eroder satisfies

    D(u || v) = D(u) || D([d(u)] || v).

Indeed the new boundary gate is idle on zero. Otherwise the entire
positive occupancy participates at the start of the right-hand sweep.
Emptiness of the right-hand factor before that sweep is allowed.
Consequently a marked prefix shrinks by one precisely when the
corresponding last site is positive in the larger C output. The
boundary gate preserves positivity at its own left site.

For a nonempty word a that erases, write T(a) for the time to empty,
c(a) for the final emitted packet, and

    V(a) = T(a)-c(a).

If a has an erasing extension a||v, then a erases too and

    V(a) <= V(a||v).                                       (1)

Prefix coupling first gives T(a)<=T(a||v). Just before tick T(a)
the head in the longer process is c(a), the only remaining site of
the prefix. Until the last tick of the longer process that head can
grow by at most one per tick, by the first inverse gate. Hence the
increase in final packet size is at most the increase in lifetime,
proving (1).

On a word with all prefix masses at least their widths, D preserves
these inequalities. A positive left cell at an inverse gate keeps at
least one unit and its preceding prefix is adequate already. Removing
a final positive c decreases mass minus width by c-1. Thus on a
successful erasure at initial excess s,

    sum_(emissions c) (c-1) = s.

At most s emissions carry more than one unit. In particular every
emission from a Catalan input is a singleton, even if it eventually
gets stuck.

## 2. Every level of the shortest controlled path

Let X be a Catalan occupancy word of mass m and w its list of particle
positions. Suppose p=w_last>0. Write a=X[:p] and r=X[p]. From a,
let D emit packets of sizes c_1,c_2,... at times t_1,t_2,....
Then under the inverse clamped rule L the last position of w falls by
one at exactly the times

    r-1 + t_j + sum_(i<j) c_i.                             (2)

To prove this, first use r=1. The occupied part of w undergoes C
through its current last site on each L step. On an empty terminal
of C a the extra one is unaffected. On a positive terminal c,
the last inverse gate takes (c,1) to (c+1,0). Thus the first packet
lowers the last position by one and leaves c+1 copies at that new
site. By [the inverse tie rule](pulse-lift-reverse.md#1-backward-comparison-and-a-suffix-realizing-equality),
appending one more tied rank delays the entire sequence of future
last-position drops by one. This handles general r and, after each
drop, gives the delay c before the shorter problem's drops.
At level zero the trajectory is already packed. These arguments
also apply if the process never emits another packet.

It follows that g(w) is finite exactly when a erases. In that case

    g(w) = m-1+V(a),                                       (3)

since r+sum c_i=m. In particular if w belongs to the packed basin,
so does every Q_i w obtained by capping all positions at site i.
For 1<=i<=p simply use (1) on X[:i], and for i=0 the result is packed.

For these w put

    lambda_i(w) = g(Q_i w)-g(Q_(i-1) w),         1<=i<=p.

Now (1) and (3) give exact nonnegative values

    lambda_1(w) = m-X[0],
    lambda_i(w) = V(X[:i])-V(X[:i-1])            for i>=2.    (4)

In particular changing the entire suffix at and beyond i, even its
mass, has no effect on a level i>=2 contribution whenever defined.
The sum of all the contributions is g(w).

Take z=F w and q=p(z). The inverse run formula implies L z=Q_q w.
Indeed changing the final inverse wall leaves all recovered run
starts unchanged and caps exactly the interior of the final run.
When z is nonpacked, g(z)=1+g(L z). Thus for every step

    1+g(w)-g(z) = 1[q=0] + sum_(q<i<=p) lambda_i(w).         (5)

Summing around an F cycle in the packed basin gives its full length.
On an actual descent all sites q+1,...,p had occupancy one, because
the final output run recovers that part of the old word as a unit
ramp. Hence all prefixes X[:i] in (5) with q<i<=p have the same
excess m-1-p. They differ there by appending individual singletons.

## 3. Balanced inputs and the usual erasure

Use the [contact conjugator](../../../reflection-bridge.md#3-induction-through-the-first-prime-component)
U on Catalan words, with U the map called F in that section.
If S is its tail triangle and D_0 the ordinary particle reversor,
the established identities are

    D_0 = A S U,       S B = A S,       D_0 A = A^(-1) D_0.

Consequently U^(-1)=D_0 A S=A^(-1) D_0 S, and C U=U A.
Also U preserves prime factors and fixes singleton factors. A
Catalan word has a positive terminal precisely when it ends with
a singleton factor. Therefore

    D U = U G

on the balanced domain. Every emission time agrees. In this case
V(U x) is the G erasure time of x minus one when it erases.

For X=O_m the position word is the ramp W_m. All the prefixes in
(4) are fixed by U. Thus lambda_i for i>=2 is exactly the increase
in ordinary G time from O_(i-1) to O_i. Equation (2) also yields
a second proof of the [ramp formula](pulse-lift-reverse.md). The
j-th drop from W_m is at the j-th G deletion time of O_(m-1)
plus j-1, and the packed ordinary root erodes to O_(m-1) in m-1
steps with one deletion.

## 4. Converting a general first hit to one packet

Let K be the [ordinary contact reflection](../../../reflection-bridge.md).
For 1<=b<m define

    R_b = S^(-1) A^(2b-2) K S.

It is an involution reversing B. Moreover it preserves the predicate
that some particle lies at or above b.

To check the latter claim, write M_i(x) for the test that all mass
lies at sites through i. For 0<=i<=m-2 one has

    M_i(S x) = M_i(B^i x).

Indeed in the tail triangle the last operation at cut i is occurrence
i of gate i, with zero occurrences at cut zero. The same occurrence
determines the cut in B^i. In both schedules occurrence r of a gate
uses the right neighbor's occurrence r and the left neighbor's
occurrence r-1, with initial values where absent. The triangle has
exactly j occurrences of gate j and hence includes all dependencies
of occurrence i at gate i. This proves the claimed identity.

Now M_i(S^(-1) x)=M_i(A^(-i) x) by S B=A S. At i=b-1 we obtain

    M_i(R_b x) = M_i(A^i K S x)
               = M_i(K A^(-i) S x)
               = M_i(A^(-i) S x) = M_i(x),

since K preserves the final particle position. The calculation
uses only O(m) sweeps or O(m²) gate work.

Start at an occupancy word X with p<b. Set Y=R_b X and
a=Y[:b+1]. All m units lie in a and its final site is empty.
Run D to its first packet. Until emission, every sweep of C on
the full Y agrees with the shorter sweep and leaves the trailing
zeros alone. At a first packet c at time t with remainder v,
the full C output is

    v || 1^c || 0^(m-b-c).

Indeed the remaining inverse gates pass the surplus of c along
the zeros, leaving one at each visited site. The bound c<=m-b
follows from the prefix condition. Consequently t is exactly the
first time B^t X has a particle at or above b, with endpoint

    R_b(v || 1^c || 0^(m-b-c)).

The no-emission case means the hit never occurs. The packet
initial excess is m-b-1. At target b=m-1 it is zero, so Section 3
applies directly. At lower targets the arbitrary-excess packet
process retains the required first-hit interpretation.

Run `python -m unittest pulse_lift_packets_tests`. The checks cover
arbitrary-mass composition, all balanced words through width eight,
every controlled-distance level and every ordinary first hit through
width seven, including absent hits.
