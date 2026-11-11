# Uniform local conservation laws: an exact theorem and a stability bound

The fixed Snaperz sweep has no nontrivial uniform nearest-neighbor
additive conserved density. This permits arbitrary nonlinear dependence
on the two occupancies, and coefficients in any abelian group. For real
densities there is a quantitative version: a uniformly small conservation
defect forces the observable to be uniformly close to total mass.

The model is a spatial sum, not an arbitrary invariant. The same density
must be used at every position and width, and conservation is required
on all Catalan states. This does not classify nonlocal invariants,
width-dependent densities, boundary-specific functions, or quantities
defined only on the canonical orbit. No period-time lower bound follows.

This is a different contract from requiring every local gate separately
to preserve an encoding. Only the prescribed full sweep is used here.
It also differs from searching fixed-degree polynomial features: the
density can be any function on integer pairs.

## 1. Statement and a finite set of probes

Let h(a,b) take values in an abelian group, with h(0,0)=0. For a finite
nonnegative word x, pad by zeros and put

    Q_h(x) = sum_i h(x_i,x_(i+1)).

Fix M>=3. Suppose Q_h is invariant under every ordinary sweep on every
Catalan state of mass at most M. Then there are a group element c and
a function u, with u(0)=0, such that

    h(a,b) = a*c + u(b)-u(a)        whenever a+b<=M.       (1)

In fact c=h(1,1) and u(a)=h(0,a). Conversely (1) makes Q_h(x)=c*sum x_i
for every finite word of mass at most M, since the u terms telescope.
The conclusion therefore holds on arbitrary finite words, including
non-Catalan words and words with arbitrarily many zero gaps.

Only the following genuine Catalan transitions are needed:

* Each root expansion R_a -> (1,...,1), 1<=a<=M, using a-1 sweeps.
* The two-step path (2,0,1) -> (1,2,0) -> (3,0,0).
* For a,b>=1, a+b<=M, the one-sweep identity
  (a+1,0,b-1,0,...) -> (a,b,0,...).

The last identity at a=b=1 is just (2,0)->(1,1). Counting repeated
probes, there are M(M-1)+2 transitions. They are constructed without
enumerating any complete canonical or foreign cycle. The exact result
holds over finite coefficient groups too; it is not a characteristic-zero
rank argument.

## 2. Proof

Write F(a)=h(0,a)+h(a,0), F(0)=0, and c=h(1,1). Root expansion gives

    F(a)=F(1)+(a-1)c = ac+d,       a>=1,
    d=F(1)-c.

The two-step width-three path gives F(2)+F(1)=F(3), hence d=0. No
division is used. Thus F(a)=ac for every a<=M.

For positive a,b, the merge probe has input charge
F(a+1)+F(b-1)=(a+b)c. Its output charge is

    h(0,a)+h(a,b)+h(b,0).

Substitute h(b,0)=bc-h(0,b), and rearrange to obtain (1). Cases with
a=0 or b=0 follow directly from the definitions. The converse is the
telescoping identity. This proves the theorem for every cutoff M, and
therefore for all occupancies when the conservation assumption is uniform
over all widths.

## 3. Almost-conservation has a quantitative limitation

Now let h be real valued. Suppose the absolute one-sweep defect of Q_h
is at most epsilon on the finite probe family above. There is no need
to assume a bound on any other transition. With the same c and u, put

    d(a,b)=h(a,b)-ac-u(b)+u(a).

For a+b<=M the proof yields

    d(0,b)=0,
    |d(a,0)| <= (a+4) epsilon,           a>=1,
    |d(a,1)| <= (a+1) epsilon,           a>=1,
    |d(a,b)| <= (a+2b+3) epsilon,        a>=1, b>=2.       (2)

To see this, write

    F(a)=ac+d+e_a,    e_1=0,    |e_a|<=(a-1)epsilon.

The root paths give the last bound, while the width-three path gives
|d+e_2-e_3|<=2epsilon and hence |d|<=5epsilon. In a merge probe the
remaining error is at most epsilon. For b>=2, its residual is
d+e_(a+1)+e_(b-1)-e_b plus that error. For b=1 the d terms cancel.
These are exactly (2).

Sum (2) over a zero-padded word x of mass m<=M. Positive left endpoints
contribute total at most m, twice their positive right neighbors at
most 2m, and the remaining constants at most four times the number of
positive cells, hence at most 4m. The gauge telescopes, giving

    |Q_h(x)-c*m| <= 7m epsilon.                          (3)

In particular any two equal-mass words x,y satisfy

    |Q_h(x)-Q_h(y)| <= 14m epsilon.                      (4)

Thus a separation margin Delta in this class forces a probe defect of
at least Delta/(14m). This limits uniformly almost-conserved real scores.
It does not address average-case accuracy, probabilistic guarantees,
false-positive filters without a conservation requirement, or nonlinear
combinations of nonconserved scores.

## 4. Larger support: what a finite rank certificate can establish

There is a useful locality bridge from Catalan conservation to arbitrary
finite words. For a word x of width L and mass m, put H=r+L+2 and embed
it as

    (H) 0^(r+1) x 0^m.

This is a Catalan state of mass and width H+m. During one sweep the root
and x evolve independently, and their occupied supports remain separated
by at least r zeros. Thus the additive charge splits before and after
the sweep. Subtract conservation on the isolated root R_H to obtain
Q(Ax)=Q(x). The same argument applies to any density of support r.
Accordingly, uniform all-width Catalan conservation implies conservation
on every zero-padded finite word. At a fixed cutoff the domains differ:
testing width-L words of mass at most M uses Catalan masses up to
M+r+L+2, not just M.

For a density on r consecutive cells and a mass cutoff M, its non-vacuum
table has

    E = binom(M+r,r)-1

coordinates. There is always a space of trivial densities of dimension

    V = binom(M+r-1,r-1):

one mass density, and V-1 discrete gradients
u(x_1,...,x_(r-1))-u(x_0,...,x_(r-2)). The corresponding de Bruijn graph
has all (r-1)-words of mass at most M as vertices. It is strongly
connected, because zeros may be appended to reach zero, and then the
coordinates of any target vertex may be appended. Its gradient space
therefore has dimension V-1 over every field. Mass is independent of
gradients: a cycle containing one unit and otherwise zeros has mass
sum one.

Construct rows Q(Ax)-Q(x) from finite words. If E-V such rows are
independent over F_2, their integer matrix has an odd nonzero minor.
Over Q or R its rank is therefore at least E-V; the known trivial
densities give the matching upper bound. Consequently these finite
rows prove that every conserved density at this cutoff is mass plus
a discrete gradient. They also prove that conclusion over F_2 itself.
An incomplete rank is inconclusive for other sample sets or larger caps.

This is a finite-mass theorem when a certificate succeeds, not an
all-support or all-mass classification. A charge whose first nontrivial
values occur above the tested cutoff is not excluded.

The use of local conserved densities as a diagnostic has precedent in
integrable cellular automata; for one rigorously integrable class see
[Gombor and Pozsgay](https://arxiv.org/abs/2112.01854). No result from that
paper is assumed for Snaperz, and the absence of nearest-neighbor charges
does not prove nonintegrability.
