# A static inventory route: an exact small alphabet, an unproved fibre bound

This tests the proposed structural alternative to return-map compilation.
The question is whether a canonical state has a short **static** description,
without requiring that description to update autonomously. Such a theorem
could bound the period itself and make literal counting subexponential.
No such canonical description theorem is proved here.

There is an elementary subexponential alphabet: the unordered inventory of
positive occupancies together with their following zero-run lengths. The
missing information is their order. An upper bound on the number of
canonical arrangements sharing an inventory would suffice. A finite census
of small fibres alone is not evidence that this bound holds asymptotically.

## Exact inventory count

Write each nonempty Catalan state uniquely as a sequence of blocks

    (a, 0^(l-1)),   a>=1, l>=1.

Its inventory records the multiplicity of each pair (a,l). Both the sum
of the block masses and the sum of their lengths are n.

Conversely, every multiset of these pairs with equal total mass and length
has a Catalan arrangement. Put the blocks in any order and rotate them
just after a minimum of the partial sums of a-l. The new partial sums
are nonnegative. Within a block the height first rises by a-1 and then
decreases by one at each zero, so its minimum is at an endpoint. Thus
nonnegative block-boundary heights give all the Catalan inequalities.
The code constructs this rotation without an orbit computation.

Consequently the number I_n of possible inventories is exactly

    I_n = [u^n v^n] product_(a,l>=1) 1/(1-u^a v^l).

An unbounded-knapsack dynamic program computes I_0,...,I_n with
O(n^4) integer additions and O(n^2) coefficient storage. These are
inventory counts; multiplying them by all possible arrangements would
recover an exponential domain, not the root cycle.

## A subexponential bound, and the actual missing theorem

Set u=v=exp(-delta), with delta>0. Nonnegative coefficients give

    log I_n <= 2n delta
               + sum_(r>=1) 1 / (r (exp(delta r)-1)^2)
            <= 2n delta + zeta(3)/delta^2.

Here the first sum follows by expanding -log(1-z), and the second
inequality uses exp(x)-1>=x. Setting delta=(zeta(3)/n)^(1/3) proves

    log I_n <= 3 zeta(3)^(1/3) n^(2/3).

No asymptotic partition theorem is needed. One may replace zeta(3) by
5/4, using 1+1/8+integral_2^infinity x^-3 dx=5/4 as an upper bound.

Let M_n be the largest number of states **on the canonical root cycle**
with one fixed inventory. Then

    p_n <= I_n M_n.

Thus a proof that log M_n=o(n), for example M_n<=n^c for a fixed c,
would prove a subexponential period and hence a subexponential exact
counter by ordinary simulation, including terminal-visit parity.

This is a sufficient criterion, not an established bound. Since M_n<=p_n,
subexponential M_n is also equivalent to subexponential p_n after using
the bound on I_n. The reformulation does not make the missing theorem
easier by itself. Nor does a canonical census compute M_n cheaply: it
already traverses all p_n states.

The all-domain version is false. Take k copies each of (2,0) and
(3,0,0). Every ordering is Catalan, giving binomial(2k,k) distinct
states with the same inventory at width 5k. This makes no claim that
these states lie on one cycle, or on the canonical cycle. Earlier
histogram-factor obstructions also concern different requirements:
the proposed static inventory need not be conserved or autonomous.

Even canonical order is not determined up to rotation and reflection.
At width five, root phases three and nine are (2,1,1,1,0) and
(2,1,1,0,1). Their block inventories agree but their cyclic block orders
are not dihedrally equivalent. This rejects that specific decoding rule;
it does not reject a polynomial multiplicity bound.

## Decision and validation

The implementation supports exact finite census and explicit budgets.
Packed inventory keys are collision-free integer encodings, not hashes.
An exhausted budget reports observed multiplicities as lower bounds and
does not certify their maximum. Every sweep, gate, inventory coordinate,
and retained key is charged. The key-byte count excludes dictionary and
integer overhead and must not be described as total memory.

Tests compare the generating-function count with every Catalan state
through width nine, reconstruct every resulting inventory, check the
canonical census independently at small widths, and cover incomplete runs
and the failed dihedral decoder.

Do not start a larger census or fit a period-growth law from these data.
Continuing this route requires a structural restriction on **canonical
block order**, with a proof that controls the whole fibre. Without that
restriction, the small alphabet is a reformulation of the open problem,
not a successful embedding or an exact long-return transformation.

```sh
python -m unittest test_spatial_inventory
```
