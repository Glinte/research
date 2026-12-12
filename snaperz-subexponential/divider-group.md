# What an external pulse drive can do to a divider

Consider the [divider](frontier-divider.md) with its initial clock
removed. Allow a prescribed bit at each tick. Use ordinary forward
time, in coordinates \(y_i=q-1-z_i\) for radix \(q\ge2\).
The actual blocks have \(q=4\). All updates use the old digits,
\[
 y'_1=y_1+v,\qquad y'_i=y_i+[y_{i-1}=0]\quad(i>1)
 \pmod q .
\]
Here is an exact count of the permutations of \(n\) digits obtainable
at one sufficiently large common length. Write \(h_n\) for its
logarithm in base \(q\). Then
\[
 h_n=\frac{(q-2)(q^n-1)+n(q-1)}{(q-1)^2}.
\]
At radix four the first values from depth zero are 0, 1, 4, 15, 58,
229, 912. A summary sufficient to compute the end state for **every**
initial state must in general use exponentially many bits. The proof
below gives an exact encoding. This result is for unrestricted drives.
It leaves open the period problem for the specific canonical drive.

## Sections and the membership test

Use products \(gh=g\circ h\). Let \(A,B\) denote one step with
input one and zero, respectively, and let \(\sigma\) increase the
first digit alone. A tree with translation \(s\) and sections \(g_i\)
sends \(iu\) to \((i+s)g_i(u)\). In this notation
\[
 A=\sigma B,\qquad B=(A,B,\ldots,B)
\]
with zero root translation for the tuple. Each section acts at depth
one less. Depth zero is trivial. Inside \(G_n=\langle A,B\rangle\)
write
\[
 \sigma_t=B^t\sigma B^{-t},\qquad
 \rho_t=A^tB^{-t}=\sigma_0\cdots\sigma_{t-1},
 \qquad H_n=\langle\sigma_t:t\ge0\rangle .
\]
This is the normal closure of \(\sigma\) since \(B\) has finite
order. A word with chronological bits \(v_0,\ldots,v_{L-1}\)
has action \(g\) with
\[
 g B^{-L}=\prod_{t=0}^{L-1}\sigma_t^{v_{L-1-t}}
\]
in increasing order from the left. Conversely any product in \(H_n\)
can be spelled this way. Replace inverses by positive powers, space
the factors by choosing successively larger indices in the same
residue classes modulo the order of \(B\), and pad with zeros.
Finiteness gives a common length for all products.

For each depth test membership and assign a vector \(m\) over
\(\mathbb Z/q\), empty at depth zero. For a tree \(g\) with root
translation \(s\) require
\[
 g_i\in H_{n-1}\quad(0\le i<q),\qquad
 \sum_i m(g_i)=0.
\]
If this succeeds, set
\[
 m(g)=\left(s,\ -\sum_i i\,m(g_i)\right).
\]

**Claim.** This test recognizes exactly \(H_n\), and \(m\)
identifies its abelianization with \((\mathbb Z/q)^n\).

Proceed by induction. With \(K_n\) the stabilizer of the first
digit in \(H_n\), the section formula gives
\[
 \sigma^{-1}\sigma_t=(\rho_t^{-1},1,\ldots,1,\rho_t).
\]
The last and first coordinates have opposite images under the lower
abelianization. Root rotation and multiplication generate \(K_n\)
from these tuples, since \(\sigma\) itself has order \(q\).
In particular all members meet the test. Write \(D_{ij}(x)\) for
the tuple with \(x\) at \(i\) and \(x^{-1}\) at \(j\), identity
elsewhere. Products of rotated adjacent pairs give every
\(D_{ij}(\rho_t)\). The elements \(\rho_t\) generate the lower
group by \(\rho_t^{-1}\rho_{t+1}=\sigma_t\).

For \(q\ge3\), commutators between such pairs at \((i,j)\) and
\((i,k)\) with three distinct indices are supported at \(i\) alone.
In fact each side may use products of pairs, realizing arbitrary
lower elements at the shared coordinate. This proves
\[
 K_n'=(H_{n-1}')^q .
\]
For \(q=2\) the lower group is abelian by induction, as follows
also from the size calculation below, so this equality holds there
too. Modulo this direct product the pair differences generate every
tuple of sum zero. This proves sufficiency of the test.

Write \(M=(\mathbb Z/q)^{n-1}\). We have
\(K_n/K_n'=I=\{(x_i)\in M^q:\sum x_i=0\}\). Conjugation by
\(\sigma\) rotates this tuple by one. Abelianizing the semidirect
product with \(\langle\sigma\rangle\) gives the root translation
and the quotient of \(I\) by rotation differences. In that quotient
all adjacent differences with entries \(x,-x\) are equal for
fixed \(x\). They generate, and the rotation-invariant expression
\(-\sum_i i x_i\) maps each to \(x\). This proves the claimed
isomorphism without any field assumption. Counting the tuples gives
\(h_0=0\) and \(h_n=1+qh_{n-1}-(n-1)\), yielding the formula
above. For \(q=2\) this is \(h_n=n\), so the group is abelian,
completing that induction as well.

## Pulse moments and the missing time coordinate

The section formula for \(\sigma_t\) gives
\(m(\sigma_t)=(1,m(\rho_t))\). Summing over earlier indices
therefore gives
\[
 m_j(\sigma_t)=\binom tj,\qquad
 m_j(gB^{-L})=\sum_{t=0}^{L-1} v_{L-1-t}\binom tj\pmod q
 \quad (0\le j<n).
\]
These moments are all the abelian information in the normalized
action. At \(q=2\) they determine the entire permutation. At
\(q\ge3\), each vector leaves \(q^{h_n-n}\) possible actions.

The index of \(H_n\) in \(G_n\) is the order of \(B\) modulo
\(H_n\). To accept \(B^k\), the lower \(B^k\) must be accepted
and the extra contribution of \(\rho_k\) at coordinate zero must
have vanishing moments. By the formula these are
\(\binom{k}{j}\) for \(1\le j<n\). The conditions are nested
as the depth grows, and the accepted \(B^k\) itself has zero
moments by induction. The index is one for \(n\le1\). Otherwise it is
\[
 \lambda_n=q\prod_{p\mid q,\ p\ \mathrm{prime}}
               p^{\lfloor\log_p(n-1)\rfloor}.
\]
Indeed, \(j\binom{k}{j}=k\binom{k-1}{j-1}\) proves sufficiency.
For necessity take \(j=1,p,p^2,\ldots\) in turn. At \(j=p^b\)
the preceding constraint implies \(p^b\mid k\). For \(1\le a<j\)
the valuations of \(k-a\) and \(a\) coincide, so
\(\binom{k-1}{j-1}\) is a unit at \(p\) and this constraint forces
\(v_p(k)\ge v_p(q)+b\).

## Storing an action

[The implementation](divider_group.py) takes the root moment vector,
then records the first \(q-2\) child vectors independently. The last
two are forced by their sum and weighted sum since their indices
differ by one. Recurse on all children with their vectors supplied.
This is a bijection from \(h_n\) digits to normalized actions,
including at composite radix. [Tests](test_divider_group.py)
compare with direct generation at small depths, the physical digit
rule, and independent evaluations of the binomial moments.
