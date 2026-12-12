# A direct crossing between small wall addresses

Use the [wall stacks](wall-stacks.md) at site k, width $k+1$, mass
$M\ge k+1$. For a wall address i of length $k-1$ write

$$
 q=(1,i_1+1,\ldots,i_{k-1}+1),\qquad m(i)=\sum q_j=k+\sum i_j.
$$

Here m is the length of the wall code $C_i$. The birth mass $B_i$
can be much smaller than $m(i)+1$. Use $e_i$ for the last positive
state of the run with address i and K for the contact reflection.

Two different involutions on positive compositions now describe the
matching of wall runs.

* The mass-independent positive matching Q is exactly the stopped-time
  [involution J](orbit-method-scattering.md) in the coordinates q.
* Starting at $e_i$ with $m(i)<M$, after exactly $m(i)+k$ sweeps the
  ordinary state is $K e_{L i}$, where [L](orbit-method-mass.md)
  preserves the address mass. Along this entire interval an interior
  **entry** $K e_j$ with $m(j)<M$ can occur only if
  $m(i)+m(j)\ge M+k$.

Consequently, for $2b<M+k$ the reflected exterior matching induced
on $m(i)\le b$ is simply L with weight $m(i)+k$. Here the induced
matching means starting at such a run end, crossing one or more zero
intervals and stopping on the first *entry* whose reflected end has
address mass at most b. The [algorithm](orbit_method_wall.py) also
counts the positive visits and runs inside the crossing. It takes
$O(k^3)$ gates, independently of the size of the digits. The diagonal
$M=k+1$ allows only the all-zero address in this guaranteed range.

## 1. Identify the positive matching

If $M>m(i)$, the [initial-tree reflection](peak-gap-code.md) gives

    K e_i = V_M(q) = (M-m(i),q_2,...,q_k,1).

Conversely any fully positive terminal entry has this form. Each entry
ends in one, and every fully positive word ending in one is an entry,
by the inverse last gate. These words determine i uniquely.

Put $Y_M(q)=q\Vert(M-m(i))$. The first $M-m(i)-1$ sweeps from
$V_M(q)$ transfer a unit through the positive word each time, reaching
$Y_M(q)$. The terminal then stays positive for exactly $u(q)$ further
ticks before the first drop of the marker on q. The inter-drop gaps
in reverse chronological order are the remaining parts of Jq. Thus
the address of this entry is Jq. Since Q is mass-independent, the
formula holds at every mass where i exists.

Writing $s(q)$ for the total marker clock, the positive-run equation
also gives

    M - B_i + g_i = M - m(i) - 1 + u(q),
    B_i - g_i = 1 + m(i) + m(Q i) - s(q).

Here $m(Qi)=s(q)-u(q)$, and Q preserves both birth data.

## 2. Cross an entire stopped marker and a head expansion

Since $K=A^{1-M}D$ reverses A, the displayed formula for $K e_i$
implies

    A^(m(i)) e_i = D Y_M(q).

By the positive-composition rule for L, the next k sweeps give

    A^k D Y_M(q) = V_M(L q).

In particular the total elapsed time is independent of M. The head
at the intervening point $D Y_M(q)$ is $M-m(i)+k$. The tail begins
in zero because the first part of q is one. Injections into such a
tail move its first zero forward exactly one place until it leaves
the tail. Indeed the injection preserves the initial positive run,
pulls at the first zero and leaves a zero immediately after it.
Thus fully positive states cannot appear in the first $k-1$ of
these final k sweeps.

For the other part of the interval, start at $e_i$ with its stopped
marker. Its earlier prefix has code $C_i$ and mass $c\le m(i)$.
The marked pile starts at $M-c$. Its first move is a drop, giving
one more unit to this pile. There are exactly $m(i)-c$ zero steps
which could each cost it one unit. By the same pile argument as in
the [composition passage](orbit-method-mass.md), after that first
drop the marked pile always has at least $M-m(i)+1$ units. It is
strictly between head and terminal sites until the last drop.

An interior fully positive entry $K e_j$ must therefore include this
pile among its internal sites. Since the other internal cells are
positive too,

    m(j) = 1 + sum of internal occupancies
         >= 1 + (M-m(i)+1) + k-2 = M+k-m(i).

The case $k=1$ has no such interior. This proves the claimed bound.
For an interior departure with small address one can run the same
argument on the K-reflected crossing from $e_{Li}$. Both ends have
the same address mass. The strict cutoff $2b<M+k$ matters. At $M=6$
and $k=2$, the crossing of the single digit 2 from the run end
$(4,0,2)$ reaches $(2,3,1)$ at times two and six. Both visits have
address mass four and the prescribed endpoint is at time six.

The packed root can occur on a crossing only for the all-zero
address. Before the final drop the positive marked pile is away
from the head. After that drop the head starts at $M-m(i)+k$ and
decreases. Thus only $m(i)=k$ allows the packed head M.

## 3. Count all wall visits, including skipped runs

Track only the suffix strictly after the marked pile. The first
drop leaves it equal to (0). Between drops the marked pile is large
enough to inject at every step. On a drop the current suffix z
becomes $(0,A z)$. Thus for each digit a of i in **reverse** order,
make a injections into z, then replace it with $(0,A z)$. Finally
make k more injections. At the end z has positive entries and last
entry one. Subtracting one from each earlier entry gives Li.

Count positive terminals after each sweep and zero-to-positive
changes, including the final entry while excluding the starting end.
Each injection block needs at most $|z|$ explicit sweeps by
[saturation](binary-mass-retiming.md). Every additional sweep
increases the terminal value by one, adding one positive visit and
no run. Replacing the whole excess by a single integer addition
therefore preserves all the weights. There are k blocks with widths
at most k. This gives $O(k^3\log(m(i)+2))$ bit work including the
sweeps and arithmetic on address digits.

## 4. A smaller formula for the endpoint alone

On the digits i define a triangular change of variables

    E(empty) = empty,         E(a,z) = (a,I E(z)).

Its inverse outputs the first coordinate and continues with A applied
to the remaining suffix. Then

    L i = E^(-1) A D E i.

To prove this, take any positive word y. Write $a=y_1$ and let
$D(y[2:])=(h,z)$ with one-based indexing. Creation gives

    D y = (h+1) || B^(a-1)(0,A z),

where B is injection. Apply D only to the tail on the right. Since
D exchanges injection with head increment, its image is
$(a-1,I D z)$. Iterating proves that the retimed tail of Dy is
E applied to the excess digits of y before its final site. In
particular, writing $H=M-m(i)+k$,

    D Y_M(q) = (H,0,A D E i).                               (1)

The [head block reflection](peak-gap-center.md) takes
$(H,0,v)$ to $(H,0,A D v)$. Here it takes (1) to $D Y_M(L q)$
since $A^{H-1}D Y_M(q)=Y_M(L q)$. This proves the smaller formula.
It shows that L preserves the number of initial zero digits, since
E, its inverse, D, and A all preserve it. For r leading zeros the
remaining action is $E^{-1} A^{2r+1}D E$ on the shorter suffix.

## 5. The reverse adjoint at this crossing

In Section 4 the digits of i are also the masses consumed by the
[adjoint procedure](orbit-method-cut.md). Let d be the last position
of q with a part above one, using d=1 when q is all ones.
At $x=D Y_M(q)$,

    G(x) = m(i)-1-(k-d),
    I^G(x) x = K(M-sum(q_2,...,q_d),q_2,...,q_d) || 0^(k+1-d).

Indeed the initial right word of the adjoint is $E(0,i)$. The head H
of x exceeds k, so a transfer to the positive left word followed by
one extension and one ordinary sweep again gives a fully positive
left word, decreasing its head by one and appending a singleton.
Every intermediate left wait is therefore exactly one. Stripping the
right head and sweeping the rest simply unpacks the next digit.
The transfers have total mass $m(i)-k$ and there are $d-1$ waits.
After the final transfer the left word is precisely the argument
of K above. For all-zero i there are no transfers or waits.

Run `python3 -m unittest test_orbit_method_wall`. This checks the
positive matching against the independent wall recursion, computes
L in three ways, tests the interior bound, weighted crossings and
adjoint formulas against ordinary trajectories, and checks a
401-digit address with the explicit gate count.
