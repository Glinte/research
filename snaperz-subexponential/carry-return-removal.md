# A unit-removal form of the whole weighted family

The [packed exit](carry-return-turn.md) gives a short change of
variables for every member of the
[arithmetic family](arithmetic-induction-closure.md), including
parameters with no known physical section. It also removes the
variable injection power from the
[collision map](frontier-rotation.md).

Use the ordinary sweep A, I=A^(-1), and the increasing inverse
gates B. Let P_j and Q_j apply A^j and B^j respectively to the
tail alone. Write e for a unit at the head, J(v)=A(v+e),

    E(a,z) = J^a(0,z),       F_(d,q) = P_d A^q E,

and write Δ(x)=(r,z) if applying x -> B(x−e) until the head
vanishes takes r steps and finishes at (0,z).

**Theorem.** For all nonnegative d,q,

    F_(d,q)  is conjugate to  Q_(d−1) Δ B^(q+1).                (1)

The conjugacy fixes the head, hence the weight a+d+q, and fixes
the packed start. This holds even on arbitrary nonnegative words
of a fixed width and mass. On the [certified sections](carry-return-turn.md)
take d=2R−1 and q=L−1. The physical B duration there uses the
output head instead of the input head, a difference that telescopes.

## 1. Direct recursion

Define S on words by S(empty)=empty and

    S(a,z) = I E(a,S z).

Every step is invertible. To undo E, apply y -> I(y)−e until the
head first vanishes and restore the number of such steps as head.
Indeed I preserves a positive head and the mass decreases, so
this always terminates. The bound on a common deficit of all
prefixes is preserved by S. For a suffix z of a row with deficit
bound h, the bound is h+a−1. Appending a zero at the front
raises that to h+a. Each J then lowers the bound by one and I
preserves it. Here the bounds can be taken nonnegative, since
if a=0 we necessarily had h>=1. Thus S also permutes the
Catalan rows and preserves each fixed lower bound on prefixes.

The key identity is

    S B(a,z) = A S(a,z) = E(a,S z).                           (2)

For a proof by width induction, S on a single cell is the
identity. At longer widths use

    S(0,z) = (0,I S z),
    S(a,z) = e + E(a−1,S z)       for a>0.

If a=0, apply induction to z. For a>0 and z=(0,v), the B output
is (1,B(a−1,v)). Applying S gives (1,E(a−1,S v)), as does
J^a on (0,0,I S v). Finally for z=(c,v) with c>0 the B output
is (a+1,B(c−1,v)). Applying S gives

    e + J^a(0,E(c−1,S v)).

This is E(a,S z) since the extra unit at the front of S z
is pulled on the first injection and stays in the head on
every subsequent injection. This proves (2).

At positive x head, (2) gives S B(x−e) = S x−e. Since S
preserves whether the head is positive, it follows that

    S x = (r,I S z)        when Δ x = (r,z).                    (3)

## 2. A threshold identity including deficient words

Let Θ(a,z)=(a,Θ(I z)) with the empty base. This is the
[gate retiming](gate-history-retiming.md) to decreasing order
of ordinary gates. In particular Θ I=B Θ and for a cut i>0
with one-based sites

    H_i(Θ x) = H_i(I^(i−1) x),    H_i(x)=sum_(j<=i) x_j−i.

Write D for [particle reflection](crossing-duality.md), using
its [arbitrary mass version](family-reversal.md). Then

    S = D A Θ^(-1).

In fact Θ^(-1)(a,z)=(a,A Θ^(-1) z), so the creation recursion
D(a,v)=E(a,Dv) gives D Θ^(-1)(a,z)=E(a,D A Θ^(-1) z).
Using D A=I D proves the S recursion. For each integer h with
1<=i+h+1<=mass, the threshold H_i>h asks if rank i+h+1 is
within the first i cells. D samples that rank after i+h inverse
sweeps. Consequently

    [H_i(S x)>h] = [H_i(B^h x)>h].                            (4)

For Catalan words this identifies S with the
[opening retiming](carry-return-openings.md) threshold by
threshold. It also treats negative heights. For example, on
a nonempty width-m word of mass m−c with every prefix excess
at least −c, the terminal bit of S x is the terminal bit of
B^(−c) x. Use i=m−1, h=−c, with the one-cell and mass-zero
cases immediate. Both terminal cells are at most one since S
and B preserve the common deficit c.

## 3. Conjugacy and collision

For the conjugacy in (1) take M(a,b)=(a,S b). By (2) and (3),
if Δ B^(q+1)(a,b)=(r,z), then

    A^q E(a,S b) = S B^(q+1)(a,b) = (r,I S z).

Applying P_d gives M(r,B^(d−1)z), as claimed. This argument
does not require a sign restriction on d,q when interpreting
ordinary negative powers as inverse sweeps.

For the collision form define the two triangular maps

    K(a,v) = (a,I K(v)),        W(x) = (r,W(z)) if Δ(x)=(r,z).

Both use the empty base. Then S=K W by (3). The collision map is

    R(a,b) = K^(-1) A J^a(0,K b)
           = W B²(a,W^(-1)b).                                 (5)

Indeed apply (2) with tail W^(-1)b, then commute A with S.
Thus even with binary a the only ordinary power needed in (5)
has exponent two. To implement the triangular encoding without
unit loops one may use S and K. The standard
[injection shortcut](binary-mass-retiming.md) also bounds each
J power by a polynomial number of physical gates.

The identities give alternative [algorithms](carry_return_removal.py)
for the arithmetic family and its local collisions. They still
require an orbit count in the general packed problem.
