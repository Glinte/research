# Counting a prescribed stopped path on both sides of one projection

Fix a width-m Catalan row x. Let K denote contact reflection, P the
stopped sweep, and A the ordinary sweep with inverse I. A completion
with k extra particles is a width m+k row y projecting to x at
rank m. For two prescribed lengths a,b>=0 count y satisfying

    project(A^i y,m) = P^i x                  (0<=i<=a),
    project(I^i y,m) = K P^i K x              (0<=i<=b).

On a [stopped basin](peak-gap-stopped.md) row one can take a=T(x)
and b=T(K x), prescribing both of the shortest packed-fibre paths
in the [one-sided theorem](peak-gap-fibre.md).

For the forward path write h for the initial number of free stays
and q for the number of suppressed rises, as in that theorem. Obtain
h' and p the same way on the path from K x. Set

    t = h+h',       d = m - last(x),

with last sites numbered from zero. The count depends only on
k,d,p,q,t, symmetrically in p,q. When t=0 the minimum k is p+q
and its witness is unique. For a general delay t the costs need
not add. In the range p,q>=t the minimum is exactly

    k_min = p+q+t-2 J_t,

where J_t is the maximum length of an all-positive prefix that
the [binary marker](peak-gap-code.md) empties within t steps.
The witness count at that minimum is the number of such prefixes
of length J_t. For instance

    t               0 1 2 3 4 5  6 7 8 9 10 11 12 13 14
    J_t             0 1 1 3 3 3  3 4 6 7  7  7  8 10 10
    witness count   1 1 2 1 3 6 10 1 1 7 22 56  1  1  4

## 1. One shared suffix

Let v be the word of particles m through m+k in y, starting at
particle m's site. Its width is k+d, mass k+1, head positive, and
every suffix has mass at most its width. These conditions suffice
for recombining with x. They are preserved by both sweep directions.

The [one-sided criterion](peak-gap-fibre.md) requires head at least
q+1 in A^h v. Indeed at the end of the free stays the extra particles
sharing the last projected site must supply every suppression.
For the other direction apply the [shared-particle reflection](peak-gap-reflect.md)
at m. It reverses time, projects to K, and acts on v by the particle
reflection D. This requires head at least p+1 in A^h' D v.

Put z=I^h' v. Since D reverses A and interchanges head with initial
positive run length, the two tests are precisely

    initial positive run of z >= p+1,
    head of A^t z             >= q+1.                         (1)

The substitution z -> D A^t z interchanges p and q. When p=0 the
first condition is automatic in the positive-headed domain, so
the one-sided answer applies.

## 2. A large final head has a unique ancestor

Let sigma(u) be the time to empty the earlier prefix by the
[binary marker rule](peak-gap-code.md), with infinity allowed.
Let |u| denote mass. Suppose q>=t. The second condition in (1)
is equivalent to a unique choice of j in 0 through t with

    u=z[:j],     sigma(u)<=t,
    z[j] >= q+1+t-j-|u|.                                     (2)

The final head then equals z[j]+j+|u|-t.

To prove sufficiency follow the marked pile at site j, moving it
left on each marker drop. A pull into an effective singleton sends
the pile left and increases it by one. An incoming push from its
left leaves the pile size unchanged, since it passes one unit on.
An effective zero on its left costs one unit, as does each step
after reaching the head. These updates are valid as long as a loss
of one starts with at least two units in the pile. To check this,
first compute the sizes formally. There are j drops, |u|-j incoming
pushes and t-|u| losses. The first two counts follow from the
marker evolution, since precisely those two step types remove a
unit from its earlier prefix. The predicted final size is at least
q+1. Since each step adds at most one, the predicted size after s
steps is at least s+1. Thus every loss is legal. The suffix capacity
bound also supplies room for each push. The pile therefore follows
these updates and its earlier prefix evolves exactly by the marker.

Conversely trace the final pile back. When undoing step s its size
is at least s+1>=2. If its site had effective occupancy one, the
predecessor is the pile on the right, one smaller. Otherwise the
predecessor is at the same site, of at least the current size,
since an incoming push can only compensate the outgoing unit.
The rightmost site cannot hold two by the capacity bound. These
choices really are exclusive from the full sweep and are forced
for every forward construction above. The backward trace thus
gives a unique starting j, moving at most t sites. Its earlier
prefix empties within t steps. The same size formula proves (2).

## 3. Closed sum above the delay

Let B(w,s) count mass-s words of width w with every suffix mass
bounded by its width. The ballot formula gives

    B(w,s) = (w-s+1) binom(w+s+1,s) / (w+s+1)    if 0<=s<=w,
           = 0                                    otherwise.

Let N_j count length-j words u with sigma(u)<=t and every entry
of u[:p+1] positive. Count them by decoding each length-t binary
string once. For q>=t the answer is

    sum_(j=0..t) N_j B(k+d-j, k-q-t+j-max(0,p-j)).             (3)

Indeed after choosing u, subtract the required pile in (2), and
one unit from each of the next max(0,p-j) mandatory positive sites.
This leaves the indicated mass on k+d-j sites. It is nonnegative
precisely when there is enough total mass. The pile requirement
is positive because |u|<=t and j<=t<=q. Removing the units preserves
all suffix bounds. On restoration those bounds hold automatically
through the mandatory sites by the nonnegative prefix surpluses
of u and positivity of the restored entries. The later bounds
are unchanged. Uniqueness in (2) prevents double counting.

When both p and q are at least t, all of u must be positive and
the ballot mass becomes k-p-q-t+2j. The largest j gives the first
nonzero term, proving the minimum and multiplicity above. At t=0
the unique minimum has extra q at the last pile of x, then p
singletons, with trailing zeros.

## 4. A finite cone at lower thresholds

By symmetry the remaining case has p,q<t. Take the initial prefix
of z of length l=min(k+d,t+1) and cap each letter at R=q+t+1.
This prefix tests (1) exactly. Forward sweeps use at most one
additional site to the right per tick. Two inputs agreeing after
capping at R give outputs agreeing after capping at R-1, since
a large input either moves left into a singleton or loses at most
one unit when pushed. The cap remains at least two before the last
tick. Thus the capped prefix suffices through time t.

Enumerate capped prefixes with surplus at least 1-d at every cut
and total mass at most k+1, and retain those passing (1). The cap
does not discard a valid prefix, since R>=l. If the capped prefix
has mass M and e saturated entries, its contribution is

    B(k+d-l+e, k+1-M).

Indeed the remaining suffix has length k+d-l and the e possible
excesses are arbitrary nonnegative parts before it. The residual
mass is at most that suffix length by the surplus test. Thus all
suffix bounds including any of those e parts hold automatically.
Restoring excesses only improves the tested prefix surpluses.

## Implementation

[peak_gap_double.py](peak_gap_double.py) uses (3) whenever possible
and the capped cone otherwise. Given t,p,q,d,k, the numbers of
prefixes tested are bounded by 2^t and (2t+1)^(t+1), respectively.
Each test uses polynomial work in the parameters, including the
ballot integer arithmetic. Discovering the paths and the delay can
be costly. This counts prescribed trajectories and does not find
the canonical period.

Run `python -m unittest peak_gap_double_test` for direct suffix
orbits at k<=5,d<=4, both full projection constraints through
width seven, and minimum counts with p=q=18.
