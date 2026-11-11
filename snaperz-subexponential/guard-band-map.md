# Guard corrections as band surgery on permutation cycles

The known factorization of each Snaperz gate into an ordinary whirl and
a guarded transposition gives a surface interpretation of the entire
sweep. Start with one oriented disk per ordinary-whirling cycle and
attach one untwisted band per conjugated guard transposition. The final
boundary components are exactly the Snaperz cycles. Marking each state
with weight one and its terminal bit makes the canonical boundary carry
precisely the required period and terminal-visit count.

This is a new use of the existing factorization, not a new identification
with ordinary whirling. The permutation-to-surface construction itself is
standard; see the permutation and map discussion in
[Féray, Louf and Thévenin, *Random generation and scaling limits of
fixed genus factorizations into transpositions*](https://doi.org/10.1007/s00440-022-01170-9).
The Snaperz-specific calculation below determines the exact number of
bands and the asymptotic total genus. Neither construction enumerates the
canonical boundary cheaply.

## 1. The factorization, with its order fixed

Use function composition from right to left. At gate i the established
[guarded-whirling identity](round53.md#1-exact-recovery-of-the-older-factorization)
is G_i=W_i S_i. Here S_i exchanges the legal states with pair occupancies
(0,s) and (1,s-1), for s>=1, and fixes every other state. Put

    P_i = W_(i-1) ... W_0,       P_0=id,
    D_i = P_i^-1 S_i P_i,
    O = W_(n-2) ... W_0.

Successively moving the ordinary whirls to the left gives

    A_n = O D_(n-2) ... D_0.                            (1)

Each D_i is a product of disjoint transpositions. To obtain (1) by
right multiplication, start from O and process layers n-2 down to zero.
Right multiplication by (a b) exchanges the outgoing arrows of a and b.
Transpositions within one layer commute. This distinction matters:
applying the defect maps to an input executes the opposite layer order.

## 2. A surface whose boundaries retain the exact counts

Place the labels in each O-cycle around the boundary of a disk. At each
right multiplication by (a b), attach an untwisted band at the outgoing
boundary intervals of a and b, preserving orientation. The new boundary
successor permutation is the old permutation composed with (a b).
Repeated attachments at one label use fresh intervals in the prescribed
order. The labels remain present exactly once on the boundaries.

Induction using (1) shows that the final boundary permutation is A_n.
In particular the boundary containing R_n has exactly p_n labels and
the sum of their terminal bits is v_n. Thus, for n>=2,

    T_n = (1+(v_n mod 2))*p_n-n+1.

There is no ambiguity between a surface component and a boundary.
A component can contain many different Snaperz cycles. Restricting to
the canonical component does not select the canonical boundary.

Let V_n be the number of O-cycles, F_n the number of A_n-cycles, E_n
the number of bands, c_n the number of surface components, and g_n the
sum of their genera. Capping each boundary with a disk gives

    2c_n-2g_n = V_n-E_n+F_n,
    g_n = (E_n-V_n-F_n+2c_n)/2.                         (2)

This can also be proved without a surface theorem. A transposition
either splits a boundary in two or joins two boundaries. A split leaves
the genus unchanged. Joining boundaries from different components joins
the components and also leaves genus unchanged. Joining two different
boundaries of the same component adds one handle. These cases establish
(2) inductively, starting from disks. The implementation independently
counts those handle-creating attachments in its small audit.

## 3. Exactly how many bands are needed

Conjugation does not change the number of transpositions in S_i. Select
the endpoint of each transposition with x_i=0 and x_(i+1)>0. In the Dyck
encoding W(x)=1^x_0 0 ... 1^x_(n-1) 0 this is exactly a marked occurrence
of DDU, where U=1 and D=0: the separator before the empty cell, its own
separator, and the next up-step. Every DDU supplies one such endpoint.
The prefix condition makes the guard legal; no additional choices or
factor of two are present. Therefore E_n counts DDU occurrences over
all Dyck words of semilength n.

Let C(z)=1+z C(z)^2 be the Catalan series and E(z)=sum E_n z^n.
In the first-return decomposition U P D Q, internal occurrences lie in
P or Q. There is exactly one additional crossing DDU when both P and Q
are nonempty. Hence

    E(z)=2z C(z) E(z)+z(C(z)-1)^2
        = z^3 C(z)^4/(1-2z C(z))
        = (z^3/3) (C(z)^3)'.

Using [z^m] C(z)^3 = 3/(2m+3) binom(2m+3,m) gives the exact formula

    E_n = binom(2n-2,n-3),       n>=3;                 (3)
    E_1=E_2=0.

Equivalently,

    E_n / C_n = (n-1)(n-2)/(2(2n-1)).                  (4)

The occurrences, not just the distinct swapped state pairs, are counted.
If different layers contain the same transposition, they are separate
bands in this particular factorization.

## 4. The full surface has exponentially large total genus

Both V_n and F_n are at most C_n, and c_n<=min(V_n,F_n). Equation (2)
therefore yields the unconditional bounds

    max(0,E_n/2-C_n+1) <= g_n <= E_n/2.                (5)

Together with (4), this proves

    g_n = (1/2+O(1/n)) E_n ~ n C_n/8.                 (6)

No hypothesis about canonical period growth is used. Thus this complete
guard-factorization surface is not planar, of bounded genus, or even of
subexponential genus. A representation that explicitly stores its bands
or handles necessarily has exponential size.

The scope is essential. This does not exclude implicit surface arithmetic,
a different factorization with fewer transpositions, or a method that
constructs only enough information to compute the canonical boundary.
It also does not establish an all-n genus bound for the canonical
component: (6) concerns total genus over every component. A small observed
component count is not a proof of connectedness at arbitrary width.

## 5. What the representation leaves to solve

The positive reformulation is an exact weighted boundary problem. A useful
continuation would have to compute that boundary's label count and parity
from the Dyck description of the guards, without constructing all labels,
bands, or intermediate boundary permutations. Traversing the boundary
itself is still the original p_n-step computation.

The explicit constructor in [guard_band_map.py](guard_band_map.py) is a
finite diagnostic with a mandatory Catalan-state cap. It is not that
missing symbolic algorithm. Expanding the cap or obtaining more accurate
genus estimates would not address the missing construction.
