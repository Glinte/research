# Extending a turn path independently at both ends

The [short terminal moves](terminal-turns.md) admit **two simultaneous
extensions**. At the left, prepend a Catalan word to z. At the right,
replace h spare zeros of the code by a parked word of deficit h.
The maps on the two added words are independent. On a run of moves
they use only ordinary sweeps and reflections. There is a sharp test
for when a code block splits under the right reflection, valid even
outside the parked domain.

[Code](terminal_lifts.py) · [Tests](test_terminal_lifts.py)

## A forward construction and a sharp splitting test

Write A for ordinary sweep, I for its inverse, D for particle
retiming, K(a,x)=(a,I K x), U=K⁻¹, and

    W = A D K,     ρ = U W,     G_t = U A^t K.

For any nonnegative word B let g(B)=2|B|+mass(B). We can decide
in O(g(B)²) coordinate work if the following identity holds
**for every** suffix R.

    ρ(B || R) = ρ(B) || G_g(B) ρ(R).                          (1)

Run this scan with an initially empty working word.

* For each a of B from right to left, prepend a zero. Do a times
  the operation of adding one at the head and then sweeping.
  Sweep once more.
* While the word is nonempty, output its head, remove that head
  and sweep what remains. Count even the empty sweep.

The output is ρ(B). A hit is a sweep whose output is nonempty and
ends in a positive entry. **Equation (1) holds exactly when there
is no hit.** If the first hit is at step t, a counterexample can
be chosen Catalan of width g(B)−t+1.

Indeed, with J the injection followed by A, the
[creation rule](family-reversal.md#2-creation-and-injection-are-exchanged)
and D I=A D give

    W(a,x) = A J^a(0 || W x).

This proves the scan by the definition of U. With R present the
right word starts at W R. Each zero output at the isolated boundary
leaves the gate idle, so the right word advances one sweep. After
all g(B) ticks its output is U A^g(B) W R, as required.

For necessity let M=g(B)−t+1 and choose R so that A^(t−1) W R is
the packed root of mass M. This is possible on Catalan words by
invertibility. Just before the boundary gate at t the isolated
final entry is positive. If it is one, the gate absorbs the whole
pile M. There can be at most one unit sent back per remaining tick,
so the first |B| outputs have strictly increased total mass.

If the final entry exceeds one, the gate instead sends a unit
to the right. This case **cannot occur on the first hit**.
The previous last entry was zero, and a sweep can increase that
entry by at most one. A word of length one receiving an injection
also starts at zero on the first hit. Prepending a zero to empty
or removing the last cell does not change this argument.

The test is symmetric. Since ρ and G_g(B) ρ are involutions and
g is preserved, B passes exactly when ρ(B) passes. For example
2200 and 3010 pass. A separator at a new strict minimum of
prefix surplus suffices, by the [parked forest rule](reflection-fixed-points.md).
The test allows more cuts, including the end of 22200, a word
of mass greater than width.

## The two extensions of an edge

Use F for mirror, N for the second matching, and v for a vertex
with turn (z,c). Write m=|c|, a=head(c) or zero, and ℓ for its
lower-copy bit. Let b be the period weight from the vertex
table, already corrected for the lower copy. Set

    f(v)=|z|+a+1,          ψ(v)=m−ℓ,
    λ_F(v)=f(v),           λ_N(v)=f(v)+b(v)+ψ(Nv)−ψ(v).        (2)

These numbers are symmetric across their respective edges.
In particular λ_N(v)−λ_F(v) is exactly the [physical interval
length](terminal-section.md) t(v).

### Left

At an edge M in {F,N}, prepend X to z with X Catalan. If

    A^i X ends in zero or is empty for 1 ≤ i ≤ λ_M(v),        (3)

the edge leads to Mv with E A^λ_M(v) X prepended, where E=I^r D
on width r. At N the read has the same success or failure,
copy transition and weights.

Here are the details. During a forward read each ordinary tick
carries X by A so long as the isolated output ends in zero.
Appends leave it intact. At a reflection E A^s on a word X || P
the [balanced-cut identity](peak-gap-reflect.md) gives

    E A^s(X || P) = I^(|P|+s)(E X || D P).

Since the last bit of E Y equals that of A Y, the left part
after h inverse steps has last bit equal to that of A^(h+1) X
as long as it has run independently. This gives another |P|+s
units in (3). Subsequent reverse erasure pops affect only the
short word. Each zero costs one further inverse tick, using
another test in (3), including padded zeros when P has run out.
When testing a terminal bit with the short word empty we use
the same silence on the next tick.

For F this proves the formula with P=z and s=a+1.
At an internal N failure use the notation P,i,j,Y,s,k of the
[path proof](terminal-turns.md). Write k' for the corresponding
number of appends on the other side. The three contributions are

    λ_N = (k+i) + (|P|+s) + (k'+j).

These are the successful sweeps through the kth append, the
reflection of P, and the zero bits in the reverse reconstruction.
This is symmetric and expands to (2), using |P|=|z|+k and the
internal period weight. For an external N let d₀ be the size
of the current turn, m' the code length at the other end.
The first and last contributions are m+1 and m'+1. The middle
one equals

* d₀+1 at a quick top edge, including the extra I,
* d₀ on going from top to lower, and
* d₀+1 on going from lower to top, including the appended one.

This again gives (2) in each case and proves symmetry.

### Right

Keep a nonempty code with its head. Replace h trailing zeros by
R, a parked word with |R|−mass(R)=h. This preserves the Catalan
bounds and increases the turn size by mass(R). For F take B to
be c[1:] with those h zeros removed. For N require an internal
read and h zeros at the end of the unused word Y, and take B to
be Y with those zeros removed. In either case require B to pass
the scan. Then the edge leads to the short target with the h zeros
replaced by

    G_g(B) ρ(R).                                              (4)

Indeed the right operation is ρ on the indicated word. Apply (1)
to both R and the zero padding. At N the first failure, including
the successful prefix and the failure index, is unchanged.
Both weights are therefore unchanged. At F the head and z are
unaffected by the insertion, so the left test is unchanged as
well. In particular a passage including both incident edges at a
vertex preserves its weights. One isolated F edge need not
preserve the vertex's read.

## Whole passages

Follow N then F repeatedly, starting at v. Suppose the sum of
the **physical** times t from (2) is T and the final vertex is u.
Then (3) for the entire passage reduces to exactly the tests

    A^i X ends in zero or is empty for 1 ≤ i ≤ f(v)+T.

The final prepended word is A^(T+f(v)−f(u)) X. Indeed one pair
of reflections gives exponent λ_N(v)−f(FNv), which is positive
because it equals t(Nv) by symmetry. Its two test intervals are
nested by the same inequality. Each subsequent pair extends the
required upper endpoint by its own t and overlaps the existing
interval. The powers add by telescoping.

For a right extension that passes every edge test, all the N
edges are internal and ℓ stays fixed. The exponent after one
pair is

    g(B_F at Nv) − g(B_N at v) = b(Nv).

This follows by subtracting g(Y) from g(c[1:]) at Nv, where
the h zeros cancel. The shift over the whole passage is therefore
G_Q where

    Q = T + χ(u) − χ(v),       χ = 3m+2−a−ψ.

Indeed the two internal weights b on either side of N differ
only by the change in 3m+2−a. This proves the formula by (2).
It applies simultaneously with the left extension.

Thus the unbounded work for **applying** a supplied passage is
reduced to ordinary powers on smaller words and one interval of
terminal tests. A parked word splits into independent Catalan
factors for these powers. Finding enough repeated passages, and
bounding the size of all the resulting power queries, remain
separate problems.

## Checks

Run `python3 -m unittest test_terminal_lifts test_terminal_section`.
The tests compare the scan with particle retiming on all words
through length five with entries at most three. For every failure
they construct the stated Catalan witness. They check left and
right extensions against literal graph edges at short sizes and
the clock difference against the entire section through width ten.
