# A pulse compiler and limits on composable counts

Fix the base-four blocks of the [erodible divider](frontier-divider.md).
Take a chain of \(n\ge1\) digit blocks with a prescribed input at the
left. Call a word of slots admissible when every maximal idle run,
including an initial or final one, has length divisible by three.
Concatenation preserves admissibility. Each digit can start with the
usual hidden phase. These phases are restored to the prescribed
functions of the final digits at the end of the word.

**Theorem.** For some common length \(L=2^{O(n)}\), admissible words
realize every member of the [normalized group](divider-group.md)
\(H_n\) as the actual action on the digits. Thus a composable summary
of admissible words needs at least
\[
 2h_n=2\frac{2(4^n-1)+3n}{9}
\]
bits in the worst case, at fixed \(n\), even for **any one** of
the following tasks with a single fixed initial digit vector.

* Decide if the vector returns at the end of the word.
* Count laps to a return under periodic repetition, observing at
  the chosen boundary of each word.
* Count the output ones of the last block over the word.

Here composable means that the summary of \(UV\) can be computed
from summaries of \(U,V\), allowing their lengths too. The lower
bound holds if the algorithm only needs to work up to length
\(3L+1\). It counts the bits in a fixed-size summary, or the largest
length in a variable-size scheme since fewer than \(2^k\) bit strings
have length less than \(k\).

This is a result about an externally driven chain. A left prefix of
an actual free Snaperz orbit need not be able to deliver such drives.
There is no lower bound here for the packed-start problem, or for
algorithms that only have to handle one orbit without composing
summaries.

## Bounded commutator width

Use the notation and membership test of [the group calculation](divider-group.md).
In this section \(q\ge4\), and \([u,v]=uvu^{-1}v^{-1}\).
Every member of \(H_n'\) is the product of at most **two**
commutators of members of \(H_n\).

The assertion is trivial at depth zero. For the inductive step take
a tuple \(g=(g_0,\ldots,g_{q-1})\) in the derived group. Both the
sum and the weighted sum of its section moments vanish. Thus
\(g_0\cdots g_{q-1}\in H_{n-1}'\). Factor this product by induction
as \(D_0 D_1\), each a commutator, padding identities as needed.
Set
\[
 c_0=D_1,\qquad c_1=g_0^{-1}D_0g_0,\qquad c_i=1\quad(i\ge2).
\]
The tuple \(c\) is **one** commutator in \(K_n\). Write
\(c_i=[x_i,y_i]\) for the first two coordinates. In coordinate two
put \((x_0x_1)^{-1}\) on the first side and identity on the second.
In coordinate three put identity on the first side and
\((y_0y_1)^{-1}\) on the second. Leave all other entries trivial.
The two tuples have moment sum zero, and their commutator is \(c\).

Now put \(b_i=c_i^{-1}g_i\), so \(\prod_i b_i=1\) in order.
Take \(t_i=b_0\cdots b_{i-1}\). The tuple \(t\) has sum of moments
\(\sum_i(q-1-i)m(b_i)=0\), so belongs to \(K_n\). Then
\[
 (b_i)_i=t^{-1}\sigma^{-1}t\sigma=[t^{-1},\sigma^{-1}]
\]
as desired. For radix three the same proof removes a single leading
commutator from the product at a time, using the other two coordinates
for padding, giving width at most \(n-1\) for \(n\ge1\).

## Compiling a tree

An element of \(H_n\) can be written as \(2^{O(n)}\) powers of
\(\sigma_t\) for fixed \(q\ge4\), using \(0\le t<n\).
The key is the telescoping identity for the two-coordinate tuple
\[
 D_{ij}(\rho_t)=\sigma^i\sigma_t^{j-i}\sigma^{-j}.
\]
This follows first at \(j=i+1\) by rotating the adjacent pair in
the group calculation, then by concatenating pairs or taking inverses.
Hence
\[
 U_{ij,t}=D_{ij}(\rho_t)^{-1}D_{ij}(\rho_{t+1})
       =\sigma^j\sigma_t^{i-j}\sigma_{t+1}^{j-i}\sigma^{-j}
\]
acts by \(\sigma_t\) at child \(i\), by
\(A^t\sigma^{-1}A^{-t}\) at child \(j\), and trivially elsewhere.
Replacing every lower generator with this expression lifts any
lower word at constant cost per factor, with one auxiliary child.

Write the root translation first. Implement the first \(q-1\)
sections independently, always using the last child as auxiliary.
The remaining correction on the last child has zero moments because
the target and the partial product both pass the membership test.
Write the correction as two lower commutators. For each commutator,
lift its two arguments to the last child using distinct auxiliary
children. The lifted commutator acts trivially on both auxiliaries.
This uses at most \((q-1)+8\) lower words counted with multiplicity.
The depth-one case uses only \(\sigma_0\), and lifting raises the
largest index by at most one. These facts give the claimed bound.
The construction, including the recursive decompositions and tree
products, also runs in \(2^{O(n)}\) time for fixed \(q\ge4\).

## Timing and observation

Specialize to four. Let \(P\) be the [power-of-two bound](divider-order.md)
on the order of the depth \(n-1\) always-active step. Then
\(B_n^P=1\) by the section formula. Expand the compiled word in
positive generators. Append up to two groups of four copies of
\(\sigma_0\) so the number of copies overall is divisible by three.

Place the generators at slot indices \(t'\) counted from zero in
**inverse** physical time. These are the reverse chronological
indices for the ordinary-time action in the group calculation. To
place a copy of \(\sigma_t\), wait the least nonnegative multiple
of three for which its index satisfies \(t'\equiv t\pmod P\).
This takes fewer than \(3P\) slots since \(P\) is a power of two.
Every idle run has length divisible by three. The resulting length
is divisible by three too. Pad every drive to a common multiple
\(L\) of \(3P\), using the exponential upper bound above. This
makes \(B^L=1\), so there is no final idle correction. The actual
inverse-time action is the inverse of the compiled ordinary-time
element, which again ranges over \(H_n\).

At slot boundaries allow the input age to start at zero and follow
the [local age calculation](frontier-divider.md#synchronization).
An idle slot increments the age modulo three. An active slot always
finds age zero and leaves it zero. Thus the same induction over
digits as for constant input works with every admissible word,
and at each word boundary the age of the first input is zero.
All words can therefore be joined using the stated digit coordinates.
Each output one gives six terminal marks in the local slots of the
last block, taking account of the fixed propagation delay.

To see the lower bound, \(H_n\) is transitive on digit vectors.
Its root rotates and the stabilizer projects onto the full lower
group at each child. Given two different actions, prepend a word
of length \(L\) taking the fixed initial state to a vector where
the actions differ. For the first two tasks append a word of length
\(L\) mapping one result to the initial state. The other cannot
return there.

For the third task an appended word of length \(L\) can arrange
that exactly one result has last digit zero in \(y\) coordinates.
To prove this, descend the common prefix using the surjective
section projections. If the results first differ in their final
digit, rotate one to zero. If they differ earlier, the two distinct
child sections can be chosen independently since a third child can
absorb the required moment sum. Use transitivity on the two suffixes.
In inverse time the emitted bit tests the **updated** last digit,
so the final bit of the appended word already distinguishes the
results. To distinguish via totals alone, instead arrange the
separation after **one additional active slot**. Write the extra slot as \(F=A^{-1}\).
Choose a separator \(D\) for the two distinct images under \(F\)
by the argument just given. The length-\(L\) suffix can implement
\(F^{-1}DF\), since \(H_n\) is normal in \(G_n\). Subtract the totals
with and without this extra slot. Equal summaries would give equal
differences, a contradiction.

[Code](divider_compiler.py) returns ordinary chronological words.
Use their reversals with the physical inverse-time block tables.
[Tests](test_divider_compiler.py) evaluate the synthesized words,
check the commutator factors and follow the hidden phases for every
starting vector of a three-digit example.
