# Three hidden middle cells force loss of suffix information

This extends the obstruction from one learned partition to **arbitrary
functions of exact prefix and suffix windows**, with no limit on model
size, nonlinearity, or computational power.

Let n=k+m+l, with k,l>=1 and m>=3. Retain the first k and last l
occupancies, omitting the m consecutive cells between them. Suppose

    f(x)=phi(x[:k], x[-l:]),       f(Ax)=T(f(x))           (1)

on every Catalan state of width n. An invariant is the case T=id.

**Theorem.** For every admissible observed prefix P whose surplus is

    h=sum(P)-k,       0<=h<=m-2,

the value of f is independent of the entire observed suffix. At such
prefixes it is a function of P alone. It is not asserted constant across
different prefixes: known prefix invariants remain possible.

Three consequences matter for counting:

1. Every invariant window-recognizable set containing the root has at
   least C_(n-k) states. Explicitly enumerating such a set remains
   exponential when k=o(n), even if almost every remaining cell is read.
2. For every n>=23, exact canonical membership cannot be determined by
   the first 11 and final n-14 occupancies. Only three cells are omitted.
   This follows by comparing the forced count with the existing
   sixteen-cell suspension upper bound, without assuming period growth.
3. A separate width-50 witness works inside the erodible suspension:
   `1^50` is canonical, but `1^32 || (3,0,0) || 1^15` is not. They agree
   on the first 32 and last 15 cells. No function of those 47 observed
   occupancies can distinguish them, even with the two promise flags.

The all-width theorem uses (1) on the full Catalan domain. Its proof
cannot simply be restricted to erodible states; an explicit countercontrol
below demonstrates that domain issue. The filtered witness is independently
verified at width 50. Additional interior information, different
coordinates, histories, and unrestricted scalar counters remain open.

## 1. Suffixes, balanced fillers, and finite-image injectivity

Let T_r be the nonnegative r-cell words whose every terminal segment has
mass at most its length. These are exactly possible final r-cell suffixes
of a Catalan state, given enough mass and cells to their left. If z is in
T_r and has positive deficit `e=r-sum(z)`, then `z+e_0` is also in T_r.

The image Q=f(C_n) is finite, even for an arbitrary real or vector latent
space. Since A permutes C_n, (1) gives T(Q)=Q. Hence T is bijective on Q:
equal next values imply equal current values. For invariants this is
immediate, but it is needed for the stronger factor statement.

Fix an admissible prefix P of width k and surplus h. Let M>=m be the
current hidden width. During the induction below M grows as suffix
coordinates are shown irrelevant, while the restriction h<=m-2 remains
fixed. Form

    v=0^h || 1^(M-2-h),       w=P||v.                    (2)

The filler is nonempty because M-h>=2 and, when h=0, M>=3. The prefix w
is balanced Catalan: its zeros consume the initial surplus and its ones
preserve height zero. Its terminal sweep carrier q is therefore 0 or 1.

## 2. Two explicit completions force one more equality

For z in T_r with e=r-sum(z)>=1, define two full states using (2):

| Carrier q | First state U | Second state V |
|---:|---|---|
| 0 | w || (e+1,1) || z | w || (1,e) || (z+e_0) |
| 1 | w || (e,2) || z | w || (e+1,0) || (z+e_0) |

Both states are Catalan and have the same total width n=k+M+r and mass
n. After the balanced w, the first new occupancy is at least one and
the next two-cell total is at least two. The deficit in z supplies the
remaining prefix slack. The same argument applies to the raised suffix,
whose deficit is e-1.

Apply the exact gates to the last two hidden cells. In U the carrier
entering the visible suffix is two; in V it is zero. Gate `(2,z_0)` emits
one in the hidden region and passes `z_0+1` into the suffix. Gate
`(0,z_0+1)` emits zero in the hidden region and passes the same value.
Consequently

    (A U)[-r:] = (A V)[-r:] = A_r(z+e_0).                (3)

The first k output coordinates are also identical, since the inputs
agree through the nonempty common filler and gates run left to right.
Call that common output prefix P'.

Crucially, P' remains in the same surplus range. If h>0, the first filler
cell is zero. The boundary gate either preserves the prefix mass or
decreases it by one, so h' is h or h-1. If h=0, the first filler cell is
one. The isolated prefix's last carrier is at most one, so h' is zero
or one. Since m>=3,

    0 <= h' <= m-2.                                     (4)

This closure of the prefix restriction is what permits induction. Merely
matching one pair of output windows would not suffice.

## 3. Inductively discard every suffix coordinate

Initially f depends only on P and the visible l-cell suffix. Suppose
the first j cells of that suffix have already been shown irrelevant
for every allowed P. It then has a representation g_j(P,z), where z
contains the final r=l-j cells. There are M=m+j hidden cells.

For any z in T_r with positive deficit, construct U,V above. By (3),
their last r output coordinates agree. Their output prefixes agree and
satisfy (4), so the induction hypothesis gives f(AU)=f(AV). Injectivity
of T on its finite image gives

    g_j(P,z)=g_j(P,z+e_0).                               (5)

For any fixed remaining tail, its first occupancy ranges over all
integers from zero to the allowed maximum. Repeatedly applying (5)
equates every such value. This proves independence of one more suffix
coordinate, for every low-surplus P. It establishes g_(j+1) and preserves
the same prefix restriction. After l steps no suffix coordinate remains.

All tails used in this argument have completions: the filler and the
two hidden cells explicitly construct them. The argument compares
different physical states; it is not an algorithm for advancing one
trajectory or skipping a long clock.

## 4. Boundary-observed invariant supersets must be large

Let D be A-invariant, contain R_n, and have membership determined by
the two observed windows. Its indicator satisfies (1) with T=id.
The canonical state `1^n=A_n^(n-1) R_n` lies in D. Its prefix P=1^k has
surplus zero. The theorem therefore forces acceptance of every Catalan
state with that prefix, irrespective of its remaining coordinates:

    1^k || C_(n-k) subset D,
    |D| >= C_(n-k).                                     (6)

For k=o(n), the elementary bound

    C_(n-k) >= 4^(n-k)/((n-k+1)(2(n-k)+1))

is exponential in n. Thus a compiler that first enumerates the full
accepted invariant domain cannot run in exp(o(n)) time. The observed
suffix may have length n-k-3: retaining almost all occupancies does not
remove this bound for that class of explicit constructions.

This strengthens the earlier [prefix abstraction bound](canonical-period-bounds.md):
adding an arbitrary exact suffix window does not improve its compulsory
completion count at the balanced all-one prefix. It also applies to
arbitrary nonlinear window-based invariant predicates, independently of
how a projected graph was constructed.

Symbolically counting a large accepted set may still be cheap. That
does not make it the canonical set; the next comparison supplies an
unconditional contradiction in a range of prefix widths.

## 5. Three omitted cells can prevent exact canonical membership

For a certified section removal R with return constant c, the existing
suspension I_R contains the root orbit and has exact size

    |I_R|=C_(n-R+1)+(c-1) C_(n-R) < (c+3) C_(n-R).       (7)

If the canonical set itself were recognized from the windows, (6)--(7)
would require `C_(n-k) <= |I_R|`. To disprove this at all larger widths,
put d=R-k>0 and s=n-R. The ratio

    C_(s+d)/C_s = product_(j=s)^(s+d-1) (4j+2)/(j+2)

is strictly increasing in s, since every factor is. One exact comparison
above c+3 therefore proves the contradiction for every larger s.

For k=11 choose R=16,c=466,s=7. Then

    C_12=208012 > 469 C_7=201201,
    |I_16| at n=23 is C_8+465 C_7=200915.

Hence for **every n>=23**, no exact canonical membership predicate can
depend only on the first eleven cells and final n-14 cells, or on fewer
suffix cells. This permits arbitrary postprocessing and known width/mass;
the missing block's total mass is already determined by the observations.
Only three consecutive occupancies remain hidden.

The same comparison gives the following sufficient all-larger-width
thresholds using the existing R=3,8,16 sections:

| Observed prefix k | All n from which the window predicate is impossible |
|---:|---:|
| 1 | 6 |
| 2,3,4 | 9 |
| 5 | 13 |
| 6,7,8,9 | 17 |
| 10 | 18 |
| 11 | 23 |

These are sufficient thresholds from this comparison, not optimality
claims. The implementation returns no such certificate for k>=12;
that is a limit of the available upper bounds, not an existence result.
No growth hypothesis, ETH assumption, or empirical period extrapolation
enters this proof.

## 6. A simple collision inside the erodible suspension

At width 50 put

    x=1^50,
    y=1^32 || (3,0,0) || 1^15.                           (8)

They agree on the first 32 and last 15 occupancies and differ only in
the three omitted cells. Both are concatenations of roots, so the
proved root-append identity makes them erodible. The positive is the
canonical phase A_50^49 R_50.

Both also lie in I_16. This follows uniformly for **every** Catalan
extension of `1^32`: the shrinking-prefix certificate reaches, after
451 sweeps, the known 24-cell prefix

    (18, 0^17, 2,0,2,1,1,0).

It has the required sixteen-zero section at its front. The certificate
discards cells at times 436,...,443 and uses 13889 local gates. Prefix
coupling proves that the retained word is a prefix of the full physical
state for any Catalan continuation. This is an all-continuation statement
about entering the suspension, not canonical membership of those tails.

The newly built width-50 canonical section index accepts x and rejects
y. An independent full physical lap confirms period 439822, terminal-one
count 71672, x at phase 49, and no occurrence of y. Thus (8) is a genuine
canonical/noncanonical collision inside both supplied promise domains.
Unlike a single-tree leaf collision, it defeats **every** function of
those 47 exact occupancies and the two promise flags at that width.

The all-width forcing induction itself does not hold on the erodible
domain without additional work. For example one of its width-six pairs
is `202200` versus `203010`; their erasure cores are zero and six.
The argument really uses a nonerodible comparison there. The finite
filtered witness (8) is supplied separately to avoid conflating scopes.

## 7. Reproducible controls and accounting

The [implementation](boundary_window_forcing.py) constructs each forcing
pair in polynomial work, records the balancing carrier, and generates
the exact Catalan-ratio certificates. The [audit](results/boundary-window-obstruction.json)
includes source digests and these separately charged checks:

- 3186 forcing-pair constructions, including enlarged hidden blocks for
  induction. Independent input/output checks use 9558 sweeps and 60612
  gates; constructor carrier calculations use another 12936 gates.
- The finest exact autonomous factor through the supplied windows on
  complete domains through width eleven. There are 49 window choices;
  all 5006 tested low-surplus prefix fibers have one factor value, as
  predicted. This diagnostic enumerates 82477 states and uses 791332
  gates for their complete transition tables. Equality closure processes
  1834440 pairs; it is not a fast large-width algorithm.
- Independent diagnostic controls retain every state with lossless
  observations, collapse to one state with empty observations, and
  recover exactly the known two-valued three-cell prefix color. These
  guard against an equality-closure implementation that merges too much.
- Exact integer comparisons at each all-width threshold and at widths
  100 and 1000. These are controls; monotonicity proves the unbounded claim.
- The independent 451-step prefix certificate, the domain qualification,
  and the filtered collision. The width-50 section-index construction
  uses 14485077 gates; the independent physical lap uses 21551278 more.
  Query normalization and decoding work are recorded separately.

    python -m unittest test_boundary_window_forcing
    python boundary_window_audit.py

This rules out a broad class of partial-state membership encodings and
explicit invariant-domain compilers. It does not rule out full ordered
arithmetic predicates, refined coordinates, a cheap recursive canonical
description, or subexponential scalar counting. The original counting
goal remains open.
