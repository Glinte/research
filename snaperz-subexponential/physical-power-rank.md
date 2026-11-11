# Whole-cell power relations have exponential spatial rank

**Theorem.** Let r>=1, k>=6r+1, and n>=4k+13r+16. The exact relations

    K_+(x,y)=[y=A_n^k x],  K_-(x,y)=[y=A_n^(-k) x]

have separated linear rank at least **2^r** across the cut after
`k+2r+7` aligned **physical cells**, over every field. Every cross-spliced
input and output used in the proof is Catalan and has chi=eta=0. The
factors may use arbitrary functions of whole occupancies and may behave
arbitrarily outside that promise.

For every n>=61, taking r=floor((n-24)/37) and k=6r+2 gives rank at
least 2^r. A dyadic-power version gives rank at least 2^(n/74-2).
Consequently, replacing aligned binary bits by whole occupancy cells
does not permit a uniformly subexponential explicit bond dimension for
universal exact matrix-product power tables.

The later [layout-independent extension](layout-independent-rank.md)
uses variable hole counts at a fixed power to force exponential rank
for every ordering and every binary tree of paired physical cells.
That extension closes these particular layout escapes while retaining
the full-domain scope and the unproved erodibility qualification.
The subsequent [bit-layout theorem](bit-layout-rank.md) covers arbitrary
individual input/output bit orders and binary trees in positional binary,
and every binary contraction order of an unchanged universal tensor
network when dense or explicit universal interfaces are used.

This is a different witness from the
[erodible binary rank theorem](erodible-power-rank.md). **Erodibility of
the present family is not proved.** The theorem does not exclude an
erodible-only or canonical-only whole-cell representation, nonlinear
implicit evaluation, or scalar counting. The
witness powers take polynomial time to evaluate literally; this is a
representation-size obstruction, not an evaluation-time lower bound.
The [guarded event extension](physical-event-rank.md) gives the same
type of whole-cell obstruction for a single first event with known time.

## 1. The inverse sweep is already a local cellular rule

Put I=A^-1 and s_i=[x_i>0]. At edge (i,i+1), define the rightward flux

    f_i = x_i(1-s_(i+1))-s_i,

and put both outside boundary fluxes equal to zero. Then the full inverse
sweep is exactly

    (Ix)_i = x_i+f_(i-1)-f_i.                              (1)

Thus it is a simultaneous radius-one rule on the original occupancy
cells, without a change of coordinates. To prove (1), observe that the
provisional left output of every inverse gate is positive precisely
when its original left input was positive. The gate to its left
therefore sees the original positivity bit of its right neighbor.
For an interior cell this yields

    (Ix)_i = x_(i-1)-s_(i-1),                 if x_i=0;
             x_i+1-s_(i-1),                   if x_i>0 and x_(i+1)>0;
             1-s_(i-1),                       if x_i>0 and x_(i+1)=0.

The end cells are handled by the zero outside fluxes. This derivation
works on arbitrary finite nonnegative occupancy vectors. It also gives
a speed-one dependence cone in both directions.

## 2. Separated holes carry data in the opposite direction

Consider the local rule on a doubly infinite background. Initially all
positive entries are at least two, and every two zero cells are at
distance at least three. Call the zeros holes.

After each step:

* Every hole moves exactly one position left, retaining the separation.
* Every other cell is positive. Only the cell immediately to the right
  of a hole may have value one; all other positive cells are at least two.

This is an induction directly from (1). Immediately before a hole, the
entry is at least two and its left neighbor is positive, so its new
value is zero. The old hole receives that entry minus one, hence is
positive. A positive cell immediately to the right of an old hole gains
one; this restores any value-one exception. All remaining positive
cells keep their values.

Equivalently, each hole swaps with the positive entry immediately to
its left. The moved entry loses one for that step, then regains it on
the following step. Hole separation leaves a recovery step before the
same entry can cross the next hole. Entries initially immediately to
the right of holes receive a one-time increment; this does not affect
data placed strictly to the left of all initial holes.

Label a consecutive data block initially to the left of H holes. Its
entries can independently have values two or three. Once all holes
have passed it and one recovery step has elapsed, the block has moved
exactly H cells right with every value unchanged. The hole positions
and all nondatum values are independent of those choices. Changes in
the data are transported with their labels; no information is copied
into other cells.

## 3. A fixed-mass finite Catalan construction

For sigma in {0,1}^r, encode each bit as

    D_0=(2,3), D_1=(3,2),
    D_sigma=D_(sigma_1)||...||D_(sigma_r).

Its length is 2r and its mass is 5r. Set L=k+3 and form the active word

    U_sigma = R_4 || 2^L || D_sigma || (2,2,0)^(2r) || 2^L.

Here 2^L denotes L entries equal to two. The mass and length are

    N_0 = 4k+13r+16,    ell = 2k+8r+10.

Complete with N_0-ell zeros, then with p=n-N_0 ones:

    x_sigma = U_sigma || 0^(N_0-ell) || 1^p.                (2)

This is Catalan. R_4 is balanced, every following data/buffer/hole block
has nonnegative internal excess and positive total excess, and the
completion zeros consume exactly that excess. The optional ones are
balanced. Every source begins R_4, so chi=eta=0; sweep invariance gives
the same colors for its images.

Use zero-based positions. The data starts at a=k+7. The j-th hole is
initially at

    h_j = a+2r+3j-1,  1<=j<=2r.

A datum initially at p_0 crosses hole j at time

    t_j = h_j-p_0-j+1 = a+2r+2j-p_0.

The latest final crossing is t_(2r)=6r, for p_0=a. Therefore k>=6r+1
leaves a recovery step, and

    (I^k x_sigma)[c:c+2r] = D_sigma,
    c=a+2r=k+2r+7.                                        (3)

The finite boundaries do not invalidate the infinite-background argument.
Every datum remains between positions a and a+4r-1. That band and its
immediate neighbors are more than k cells from either end of the active
background following R_4. Equation (1)'s dependence cone makes their
evolution identical to that in the infinite background through time k.
Initially, different signatures differ only at data labels. Inductively
the local rule can propagate a difference only to a label's new position:
near each label it agrees with the common-hole evolution, and elsewhere
the compared states are equal. Consequently no difference escapes that
band or appears in a nondatum cell.

All data labels end at positions at least c. It follows in particular that

    x_sigma = P_sigma || Q,
    I^k x_sigma = U || V_sigma,                            (4)

across the same physical cut c, where Q and U are independent of sigma,
the P_sigma are distinct, and the V_sigma are distinct by (3).
No description or enumeration of the remaining image is needed for the
proof. One source is constructed in O(n) coordinates, and its image may
be computed with k ordinary inverse sweeps.

## 4. Identity submatrices and dyadic powers

For K_-, use row `(P_sigma,U)` and column `(Q,V_tau)`. Every cross pair
is exactly `(x_sigma,I^k x_tau)`, hence is Catalan with both colors zero.
Since I^k is a permutation, its relation coefficient is one exactly when
sigma=tau. This is a 2^r-dimensional identity matrix over every field.

For K_+, exchange input and output at each cell. Rows become `(U,P_sigma)`
and columns `(V_tau,Q)`, with the same identity matrix. Any representation

    K(left,right)=sum_(j=1)^D L_j(left) R_j(right)

therefore has D>=2^r. This includes arbitrary position-dependent matrices,
unrestricted scalar precision, signed coefficients, and cancellation.
The same identity witnesses require 2^r boundary states in a nondeterministic
one-way recognizer of aligned whole-cell pairs: splicing two accepting
paths that share a boundary state would accept an off-diagonal pair.
Ambiguity does not remove that argument.

For all n>=61 choose r=floor((n-24)/37), k=6r+2, and use the remaining
width as one padding. This proves the stated linear-power bound.

For n>=64, let k be the largest power of two satisfying

    k <= (6n-83)/37,

and set r=floor((k-1)/6). Then r>=1 and

    4k+13r+16 <= (37k+83)/6 <= n.

Also k>(6n-83)/74, so r>n/74-601/444>n/74-2. Repeated squaring thus
encounters an exponential whole-cell bond dimension after O(log n)
squarings when compiling these universal exact relations.

## 5. Verification and consequence for counting

[physical_power_rank.py](physical_power_rank.py) constructs the witnesses
and implements (1) separately from the existing sequential inverse gates.
The [audit](results/physical-power-rank.json) includes every signature and
cross splice through r=8, minimum-power and padded controls, dyadic powers,
and individual r=64 and r=128 witnesses. Every diagonal image is replayed
with the independent inverse gates and returned with the forward gates.
Construction by flux sweeps and both gate replays are charged separately.

The tests also compare the local inverse with the sequential inverse on
all vectors in {0,1,2,3}^m for m<=6, without a Catalan promise. They check
the data readout, both power directions, padding, and dyadic parameters.

```sh
python physical_power_rank.py results/physical-power-rank.json
python -m unittest test_physical_power_rank
```

This closes the whole-cell encoding escape for universal exact spatial
linear power compilation. It does not supply a fast long-time update for
the normalized canonical exceptions. The proved transport interval is
linear in its width; the existing clock-conservation result explains why
adding only such intervals is not an asymptotic counting mechanism. A
useful next representation must be implicit/nonlinear, use a different
contraction, or prove a narrower domain covering the actual counter calls.
