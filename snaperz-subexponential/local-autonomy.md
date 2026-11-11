# Autonomous additive local summaries collapse to mass

Conservation is not the only rigid requirement. A uniform additive local
summary cannot evolve autonomously in any informative way, even under an
arbitrary nonlinear update chosen separately for every width.

A second theorem gives a sharp fixed-width statement for the COMPLETE
local-window profile: at width n>=2 it admits an autonomous update exactly
when its window length r is at least n-1. At that point the profile is
injective and retains the entire Catalan state. Thus an explicit table of
these profiles either fails or needs one entry per Catalan state.

Let G be an abelian group and let h be a single finite-range density,
with h(0,...,0)=0, used at every position and every width. Write

    Q(x)=sum_i h(x_i,...,x_(i+r-1))

on zero-padded words. The group may be a vector space of any fixed finite
dimension, or a product of modular groups. The density itself can be
arbitrarily nonlinear in its r occupancy arguments.

**Autonomy theorem.** Suppose that for every n there is a map F_n, with
no linearity or continuity assumption, satisfying

    Q(A_n x)=F_n(Q(x)) for every x in C_n.                 (1)

Then Q(x)=c*sum(x) for every finite word x, for one c in G. In particular
the summary is constant throughout each C_n. This strengthens the
[all-range conservation theorem](all-range-local-conservation.md):
the summary is not assumed conserved in (1).

Consequently no exact autonomous dynamical encoding built from a fixed
collection of uniform additive finite-range features can retain canonical
phase or a root marker on the whole Catalan domain. A nonlinear update
does not repair the missing information. This is not a lower bound on
general period algorithms. Width-dependent densities, growing feature
families, nonlocal features, boundary terms, additional input information,
canonical-only promises, and approximate prediction remain outside (1).
An arbitrary nonlinear readout of local sums also need not itself be an
additive summary; the theorem does not automatically apply to such a readout.

## 1. Local additive observables equivariant under a group automorphism

First suppose Q(Ax)=T Q(x) on every finite word, where T is an automorphism
of an abelian group containing all charge values. Normalize the density
as before:

    q(w)=Q(w)-Q(w_1,...,w_(r-1)),     q(0,...)=0.

The same first-pair reset gives the twisted prefix identity

    T(q(1,b,z)+q(b,z,u))
       = q(b+1,0,first_(r-2)(A(z,u))).                    (2)

Comparing two values u,v either kills the last-coordinate difference or
transfers it to a prefix with one more leading zero in its tail. In the
latter case T D_in=D_out. After at most r-1 steps, T^k D=0. Injectivity
of T implies D=0. Thus the normalized density loses its final coordinate,
and this repeats down to a unary F(a).

A single unit is fixed by the sweep, so c=F(1) satisfies T c=c.
The identity (1,b)->(b+1,0) gives

    F(b+1)=T(F(1)+F(b)).

Induction therefore gives F(b)=b*c. This proves that every such equivariant
local summary is actually conserved and is a multiple of mass. No division,
eigenvalue decomposition, or assumption on the order of T is needed.

For an arbitrary normalized density, write E_T(x)=Q(Ax)-T Q(x). One
transfer has the formal certificate

    T D_in-D_out
      = E_T(z,u)-E_T(z,v)-E_T(1,b,z,u)+E_T(1,b,z,v).       (3)

After k transfers, multiply the j-th residual by T^(k-1-j) and sum.
The result is T^k D expressed using actual twisted sweep defects. The
implementation checks coefficients indexed by (density window, power of T),
so this verification does not sample a particular linear update matrix.

## 2. Why an arbitrary nonlinear update reduces to that case

Augment the summary with total mass:

    Qhat(x)=(sum(x),Q(x)) in Z direct-sum G.

This remains a uniform additive finite-range summary. Its first coordinate
ensures that equal values have equal mass; no extra assumption about h is
needed.

On the finite image Q(C_n), the map F_n in (1) is a permutation. Indeed,
A_n is a permutation of C_n, so F_n is surjective on that image and hence
injective. Therefore equality of summaries before a sweep is equivalent
to equality after it, on each C_n.

Take arbitrary finite words x,y of equal mass m and pad them to the same
length L. Put H=r+L+2 and form the two Catalan states

    X=(H) 0^(r+1) x 0^m,     Y=(H) 0^(r+1) y 0^m.

Both lie in C_(H+m). Before and after a sweep, the isolated root and the
word remain separated far enough that their charges add. Thus

    Qhat(X)=Qhat(R_H)+Qhat(x),
    Qhat(AX)=Qhat(A R_H)+Qhat(Ax),

and likewise for Y. Cancellation and the injectivity of F_(H+m) give

    Qhat(x)=Qhat(y) if and only if Qhat(Ax)=Qhat(Ay).       (4)

Consequently the rule U(Qhat(x))=Qhat(Ax) is well-defined and injective
on the set S of all attained finite-word values. It is surjective because
the zero-padded finite-word sweep is bijective. Its inverse is the finite
right-to-left product of inverse gates, starting with one extra zero cell.

The set S is an additive monoid. Place two words far enough apart that
their supports remain separated by at least r zeros after one sweep.
Then their before charges add, and so do their after charges. Hence

    U(s+t)=U(s)+U(t) for every s,t in S.                   (5)

Although the original F_n may be nonlinear and depend on n, the induced
update on this monoid is additive. It extends uniquely to an automorphism
T of the subgroup S-S, by T(s-t)=U(s)-U(t). This is well-defined by (5);
injectivity and surjectivity follow from those of U.

Every normalized density value q(w)=Qhat(w)-Qhat(w[1:]) lies in S-S.
Section 1 therefore applies to Qhat, giving

    Qhat(x)=sum(x)*Qhat(1).

Taking the second coordinate proves the autonomy theorem.

## 3. A separate fixed-width obstruction for complete local profiles

The following explicit collision does not require uniformity across widths.
For every n>=r+2, define two Catalan states

    x=(n-1,0^r,1,0^(n-r-2)),
    y=(n-1,0^(r-1),1,0^(n-r-1)).                         (6)

Their complete multisets of zero-padded length-r windows are identical.
In each input the two positive cells are farther apart than any window
can span, so the profile is the sum of their isolated profiles.

For r>=3, the sweep leaves n-2 at the head and creates a singleton at
position one. In Ay, that new singleton and the old one now form the
length-r window (1,0^(r-2),1); Ax has no such window. For r=2, the
corresponding distinguishing window is (2,0), created only in Ay.
For r=1, Ax has one more occurrence of occupancy two than Ay.

Thus even the COMPLETE local-window multiset, with no compression of its
counts, does not determine its own next value whenever r<=n-2. This rules
out an exact autonomous update on that full profile at these individual
widths, including arbitrary nonlinear or width-specific update functions.
It does not say that every projection of the profile fails at that width:
mass is a projection that works, and Section 2 concerns uniform additive
projections across all widths.

The constructor in [local_autonomy.py](local_autonomy.py) gives both
endpoints directly in O(n) output-coordinate work and zero source sweeps.
The endpoint formulas and profile equality have separate scalar checks.

## 4. The profile threshold is sharp: r=n-1 recovers the whole state

For r>=n, a window contains every occupied cell. Any window with mass n,
after stripping leading and trailing zeros, therefore gives the occupied
word. Pad it on the right to width n. Catalan states have a positive first
coordinate, so there is no unknown left shift.

It remains to prove injectivity at r=n-1. Let P be a supplied profile of
a Catalan state x, and let M be the largest mass of a window in P.
The terminal coordinate of a Catalan state is zero or one.

If x ends in zero, some length-(n-1) window contains every unit, so M=n
and the preceding reconstruction applies. Otherwise x ends in one and
its occupied span is n, so M=n-1. Strip leading and trailing zeros from
every maximum-mass window. The resulting set of distinct cores is exactly

    { trim(x_0,...,x_(n-2)) }
    together with { (x_1,...,x_(n-1)) } if x_0=1.         (7)

To see this, windows starting at or before zero can have mass n-1 only
when they omit no mass except the final unit; they give shifted copies
of the first core. A window starting at one has mass n-x_0, so it is
maximal precisely when x_0=1. Windows starting at two or later omit at
least two units by the Catalan prefix inequality. When x_0=1, that same
inequality gives x_1>=1, so the second core has full length n-1.

Each core gives a candidate by padding it on the right to length n-1,
then appending one. Hence there are at most two candidates. We now show
that only one can have the supplied profile.

When (7) has one core, the candidate is unique. When it has two distinct
cores, necessarily x_0=1 and x is not all ones: equality of its prefix
and suffix cores would force every coordinate to equal one. The only
alternative candidate is

    x'=(x_1,...,x_(n-1),1).

If x_1>=2, this candidate has only one maximum-mass core by (7), a
contradiction. Thus x_1=1. The Catalan condition then gives x_2>=1
(the n=2 case was already the all-one case). The two cores of x' are

    (x_1,...,x_(n-1)) and (x_2,...,x_(n-1),1).

Equality of the two core sets forces

    (x_0,...,x_(n-2))=(x_2,...,x_(n-1),1).

In particular the first core has full length and x_i=x_(i+2) throughout
the overlap. Since x_0=x_1=1, every coordinate is one, contradicting the
two-core case. Therefore the alternative candidate cannot have the same
profile. This proves injectivity.

The implementation `decode_profile` constructs these at most two candidates
and checks their Catalan inequalities and complete profiles. It rejects
invalid inputs rather than assuming they came from a Catalan state.
At r=n-1 this takes polynomial work in the supplied profile size, with
at most two explicit profile reconstructions. It does not compute any
long-time orbit information.

Together with Section 3, this proves the sharp statement

    complete r-window profile is autonomous on C_n
       if and only if r>=n-1,          n>=2.              (8)

Here r is positive; width one is the trivial one-state exception. In the
admitted range the summary has exactly binom(2n,n)/(n+1) distinct values. Thus compiling
an explicit autonomous transition table for complete local profiles costs
exponentially many entries. This is not a lower bound on sparse profile
storage, implicit updates, arbitrary coarsenings of the profile, or a
canonical-only counter. The same state-count distinction applies to the
original Catalan representation itself.

## 5. Verification and interpretation

Six focused tests pass. The [independent audit](results/local-autonomy.json)
rebuilds 9,006 operator-valued coefficient identities from its own window
enumeration and the scalar sweep, using 158,148 verification gates. It
checks 5,544 separate before/after Catalan-embedding identities and 3,200
separated-word additivity identities. These are formal profile equalities,
so they hold for every assignment of density values.

The finite-factor lemma is additionally checked on all 31,287 combinations
of a permutation on at most five elements and a three-valued summary.
All 3,855 autonomous cases induce bijections on their images. This is a
small implementation control; surjectivity on a finite image proves the
general lemma.

The collision formulas are independently replayed for all 1,176 pairs
3<=n<=50, 1<=r<=n-2, and for n=10,000,r=17. The small checks use 80,752
scalar gates, and the large check uses 20,000, including the appended
zero gate in the verifier. Every claimed distinguishing window changes
its relative multiplicity by exactly one.

The profile decoder is checked on all 82,499 Catalan states through width
eleven, using independently constructed profiles of lengths n-1 and n
(length one at n=1). It makes 164,997 exact reconstructions; 6,908 profiles
have the two-candidate form in the proof. A width-two sum-of-squares control
alternates between values four and two, illustrating why Section 2 needs
the all-width hypothesis and Section 3 has the threshold n>=r+2.

Run `python -m unittest test_local_autonomy` and
`python local_autonomy_audit.py` to reproduce these checks. Source hashes
and the concrete collision inputs accompany the audit.

These results settle an exact local-summary interface, not the main
canonical counting objective. In particular a construction that carries
additional boundary data or history is a different interface whose update
cost still has to be established. The prefix identities used here do not
themselves construct the long return clocks from the earlier reduction work.
