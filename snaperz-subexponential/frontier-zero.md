# Two exact scanner maps at a front zero

An internal fixed zero with two positive predecessors is already
[excluded on erodible cycles](peak-gap-scanner.md). What happens
when the first zero alternates at the front? The surviving
dynamics splits into two simple scanner maps. One branch forces
another contact test on erodible words. In either branch a
long run of sufficiently high labels copies a scanner on a
different mass shell, with the same clock and even identical
tail histories up to a phase. This gives another obstruction
to using the [counter mechanism](frontier-counter.md) on
erodible inputs.

## 1. Two sections

Use the [tail triangle](frontier-rotation.md) K and U=K^(-1),
A the ordinary sweep, I its inverse, and J an injection followed
by a sweep. Set

    R(a,v) = U A J^a(0 || K v),             G_d = U A^d K,
    V_d(a,h,v) = (h,G_d R(a,v)).

Thus V_0 is the ordinary return on head-one codes. For s=2 or 3
put d=2s-2. Use a code w=(a,h,v), of length at least two,
and the physical section

    X_s(w) = (a+d, 0^s, I^(s-1) K(h,v)).

For s=2 take a,h positive. For s=3 take both nonnegative.
Then the next return to a head above s followed by s zeros is

    X_s(V_d w),            elapsed = a+2s.                   (1)

For s=2 the leading pair stays positive and no visited section
has a third zero. The first entry of G_d R(a,v) is positive
for positive a and zero for a=0, since A preserves positivity
of the head. In particular for s=3 the alternatives of a
positive pair or a front zero are invariant.

To prove (1) use the [ordinary arithmetic returns](arithmetic-induction-closure.md)
at two and three removed coordinates. With z=K(h,v), E the
exchange and P_j applying j sweeps to the tail, the two maps on
the normalized inputs are

    P_3 A E(a,z),              P_5 E(a+1,z).

Their clocks are a+4 and a+6. In the first case h>0, so peeling
the first injection and the one full sweep gives

    (h,A³ J^a(0,Kv)).

In the second, the first injection gives head h+1 and the result
is (h+1,A^5 J^a(0,Kv)). Applying U to the new tail proves (1).

A leading run of zeros here means the consecutive zeros after
the head. Every Catalan cycle of width at least five meeting
the two-zero section either has maximal such run two and uses
the positive branch X_2, or visits the three-zero section and
uses X_3. Indeed the three-zero condition at a two-zero visit
is exactly a zero at the head of z. Every erodible cycle in
these widths meets the two-zero section, since it must meet the
double-one section by [the front-zero test](peak-gap-scanner.md)
and [these sections are phase shifts](double-one-return.md#4-exact-phase-and-terminal-count-transport).

## 2. A forced extra zero

Over the interval (1) the minimum prefix surplus at cut s+1 is

    min(a,h)-1    for s=2,
    min(a,h)      for s=3.

For s=2 the first two sweeps start with cut-three surplus a-1.
After them the leading triple is (a,1,h+1). The first entry
descends to one and the next two triples are (2,0,h) and
(1,h+1,0). Their common surplus is h-1.

For s=3 the first three sweeps start with surplus a.
The leading four after them are (a+1,1,1,h+1), the first
entry again descending to one. The final two leading fours
are (2,0,h+2,0) and (1,h+3,0,0), each of surplus h.

Thus an erodible cycle reaching three leading zeros at width at
least five must reach **four**. Indeed [erodibility requires
contact](periodic-contact-transfer.md) at cut four. At some
X_3 visit either h=0, giving a fourth zero, or a=0. In the
latter case h was zero at the preceding visit by (1).

## 3. A change of mass preserving the tail and the clock

Assume a,h>=1 and write w=(a,h,b,v), b>=d+1. Define

    B_d w = (a+d,h+d,b,v).

Let Y be the ordinary head-one section state with code B_d w.
It has width s-1 less than X_s and mass 2d greater. Then

    B_d(V_d w) = V_0(B_d w).

Both clocks are a+2s. Indeed passing the first positive b gives
R(a,(b,v))=(b,R(a,v)). Applying d sweeps inside G_d decreases
b by d and injects d more times into the tail, since b>=d+1.
This gives

    G_d(b,R(a,v)) = (b-d,R(a+d,v)),

proving the statement.

In fact for every 0<=t<=a+2s the full suffix histories agree,

    (A^(t+s-2) X_s(w))[s+2:] = (A^t Y)[3:].                  (2)

To see this put H=h+d and u=(b,v). Write Z=I² K u-e_0, where
e_0 is the first coordinate vector. Since u has
positive head, the two aligned starts are

    Y             = (1,a+d+1,H+1,Z),
    X_2           = (a+2,0,0,h+1,Z),
    A X_3         = (a+3,1,0,0,h+1,Z).

At t=1 the common suffix is I K u. At t>=2 the part of Y
starting at index two is

    J^(t-2)(0,K u).

The corresponding part of the shifted X_s starting at index
s+1 is the same through t=a+2. This follows by the same
prefix calculation as in Section 2, using the initial push
into Z and then the pull that creates the displayed zero.
For the remaining d steps X_s uses ordinary sweeps of
J^a(0,K u) where Y uses injections. Its head is 1+b and
stays at least two before each of those d sweeps. Thus the
two sequences differ only at that head. This proves (2).
It also preserves every terminal test over a full lap in this
branch.

## 4. A blocked interval in the two-zero branch

In the two-zero branch suppose

    w = (a,h,b_1,...,b_q,0,v),        q>=2,
    a,h>=1,        b_i>=3 for all i.

Throughout (1), every cut from 5 through q+4 inclusive has
**strictly positive surplus**. Indeed, by (2), X_2 has the
surplus of Y at the cut one shorter, minus five. We show Y
has surplus at least six at all cuts 3+j, 1<=j<=q.

Use u=(b_1,...,b_q,0,v). Applying K or inverse sweeps to a
word with q initial positive letters preserves prefix masses
at least their length through that stretch. In particular
K u has surplus at least two at each of those lengths.
The same is true of I K u and I² K u. Here are details for
the last two assertions, where the endpoint zero matters.

For a tail z of u starting at any b_i, the constraints on
I² K z are surplus at least one through its positive stretch.
For i=q the inverse head after two sweeps is two, since the
entry after b_q is zero and b_q>=2. Induct towards the left.
If z=(b_i,z') then

    I K z = (b_i+1, W),           W=I² K z'-e_0.

This uses positivity of z'_0. By induction W has masses at
least the lengths through the remaining stretch, so its
head is positive. Applying I again gives

    I² K z = (b_i+2, I W-e_0).

The same prefix bounds hold for I W. Both displays now give
surplus at least b_i>=3 through the positive stretch. This
proves the asserted estimates at u since q>=2.

At t=0 and t=1 the words Y and A Y are

    (1,a+3,h+3,I² K u-e_0),       (a+4,0,h+2,I K u).

Their first three entries have surplus at least six and five
respectively. The suffix estimates suffice. At t>=2 the word
is (a+5-t,h+3) followed by J^(t-2)(0,K u). At t=2 or 3
the first pair contributes at least five surplus, and the next
j+1 entries have surplus at least one by the bound on K u and
the first injection. At t>=4 the first pair has surplus at
least three. The next j+1 entries start with 1+b_1 and 1+b_2.
The remaining j-1 entries have deficit at most one by the
shifted prefix bounds on J^(t-4)(0,K(b_3,...,b_q,0,v)).
This proves the claim.

In particular, suppose the two-zero branch has at least four
positive code letters before its first zero and the third
letter never falls below three. Then the positive interior
letters all have this bound. Indeed the added-mass code B_2 w
evolves by the ordinary scanner, its first zero stays put,
and each interior letter shifts to the third position before
leaving the prefix. A zero exists since w has mass equal to
length and some letter is at least three. The blocked interval
therefore persists on the whole orbit, excluding erodibility.
This leaves the branch with small intervening letters open.

The [tests](test_frontier_zero.py) compare both maps in
[frontier_zero.py](frontier_zero.py) to ordinary sweeps, including
the contact minima, the shifted suffix at each intermediate
time and blocked cuts. Run `python -m unittest test_frontier_zero`.
