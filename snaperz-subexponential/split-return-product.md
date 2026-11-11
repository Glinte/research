# Tree cancellation gives a product return, but retains the canonical clock

**Result.** With F the leading-one return map, the operator K=A^(-1)F
has an exact interpretation as a section return of two independent
ordinary sweeps. Its complete weighted return is computable from their
two periods by an lcm, including terminal-visit parity. This can avoid
traversing a very long K cycle on split inputs.

At the canonical root, however, one factor still has the original width
n and the original period p_n. Thus this particular tree cancellation
does not reduce the canonical counting problem. The result identifies
both the genuine long-return rule and the precise failure of recursive
closure; it is not a subexponential Snaperz counter.

Here K is a new name for A^(-1)F, not either previously used reversor.
P throughout this note is the tail sweep, not the stopped sweep.

## 1. The first-prime decomposition

Write concatenation as ||. Every nonempty Catalan state x has a unique
first prime factor, ending at its first zero prefix surplus. If its
length r is greater than one, write

    x = Prim(y) || z,
    Prim(y) = (y_0+1, y_1,...,y_(r-2), 0),

where y belongs to C_(r-1) and z belongs to C_(n-r). Set

    a = x_0 = y_0+1,
    u = (1) || y.

For r=1, use x=(1)||z, u=(1), and a=1. This defines a bijection

    x <-> (u,z),

between C_n and the disjoint union of S_r x C_(n-r), where S_r is the
leading-one section of C_r. The value r is retained as part of the
description. The empty suffix has period one by convention.

Recall the existing first-return identity

    A_r^(y_0+1)((1)||y) = (1)||F_(r-1)(y),    F=E P.       (1)

All intermediate positive times before y_0+1 have head greater than one.

## 2. Exact cancellation identity

For a non-singleton first prime,

    K_n(Prim(y)||z)
      = Prim(F_(r-1)y) || A_(n-r)^a z.                    (2)

For a singleton,

    K_n((1)||z) = (1)||A_(n-1)z.                          (3)

These identities include an empty suffix.

To prove (2), first observe that the tail sweep separates across the
last zero of the prime:

    P_n(Prim(y)||z) = Prim(P_(r-1)y) || A_(n-r)z.

The smaller tail sweep preserves its Catalan domain, so its terminal
occupancy is at most one and cannot activate the appended zero.

Now apply E to Prim(v)||w, with v_0=a-1. After clearing the first
coordinate, its first a-1 injections are exactly the smaller exchange
construction with an extra trailing zero. That zero remains zero
throughout these injections, so w executes a-1 independent sweeps.
Immediately before the last injection sweep the combined state is

    (E_(r-1)v,0) || A_(n-r)^(a-1)w.

The last injection increments its head. Thus

    E_n(Prim(v)||w)
      = A_n(Prim(E_(r-1)v) || A_(n-r)^(a-1)w).

Cancel this final A_n and substitute the preceding P identity. This
gives (2). For (3), P maps a leading-one state to (1)||A(z), and E
equals A on every leading-one state.

Combining (1)--(3), one K step is exactly the positive first return of

    B(u,z) = (A_r u, A_(n-r)z)

to the leading-one section of its first component. Its elapsed B-time
is a=x_0. This is a product dynamics interpretation; the two components
are swept separately. Applying the full A_n to their concatenation
would generally couple them and is not the same operation.

## 3. A complete long-return formula

Let p_u and p_z be the ordinary primitive periods of u and z. Let h_u
be the number of leading-one visits on the ordinary u-cycle, and let
v_u,v_z be its two terminal-one visit counts. Put

    W = lcm(p_u,p_z).

The primitive product period is W. Hence the K-cycle has

    number of K steps = h_u * W/p_u,
    sum of K clocks  = W.                               (4)

There cannot be an earlier K return: the section identification is
bijective, so it would be an earlier return of the product state.

Observe the terminal coordinate of the product concatenation u||z at
every product tick, including each section input and excluding the
next section endpoint. Its total number of ones over the weighted cycle
is

    V = (W/p_z)*v_z,   if z is nonempty;
        v_u,          if z is empty.                    (5)

Thus (4)--(5) preserve the endpoint, elapsed clock, and terminal parity
without materializing the intervening product or K states. The observed
bit is not in general the last coordinate of the K state: when z is
empty, that coordinate is zero for every non-singleton prime.

A literal constructor that computes the two ordinary summaries needs
p_u+p_z source sweeps, omitting the empty factor, followed by integer
gcd/lcm arithmetic. All these source costs must be paid. If both source
periods are large and coprime, W is their product, so this is a genuine
long-cycle reduction on the specified split inputs. This does not assume
a fast power or an unconstructed orbit summary.

## 4. Why the canonical root does not become a smaller problem

For x=R_n with n>=2, its first prime is the entire state. The split is

    u = (1,n-1,0^(n-2)),       z = empty.

One ordinary sweep sends u to R_n. Therefore

    p_u = p_n,       W = p_n,       V = v_n.              (6)

The weighted K representation still yields the desired pulse count
(1+(V mod 2))*W-n+1, but computing its first factor by the implemented
source constructor takes exactly p_n ordinary sweeps at width n.
The smaller y has width n-1 only because its operator is F_(n-1), the
existing induced return map of that very same n-cell computation.
It cannot be replaced by A_(n-1).

Nor can (4) directly count F=A K by commuting its two factors. Already
at R_3,

    A K(R_3) = (1,1,1),       K A(R_3) = R_3.

The original F schedule alternates the coupling A with the product
return K. The present rule only batches uninterrupted K evolution.

Close this specific cancellation attempt as a canonical reduction.
A useful continuation would have to turn an actual canonical excursion
into split product returns while accounting for the intervening coupling
operations, or supply a different closed recursive family. The large
split-input speedup alone does not establish that missing transformation.
