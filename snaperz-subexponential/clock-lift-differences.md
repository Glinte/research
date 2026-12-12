# A fixed binary return can halve spatial difference order up to a constant

On a binary word x of dyadic length d, let h(x) be the least k such
that its k-th cyclic difference over F_2 vanishes. Here h(0)=0.
Every word has h<=d. A nonzero word of length d>1 is primitive
exactly when h>d/2. Indeed the d/2-th difference is the XOR with
the half-turn.

For the [critical flow on d boxes](orbit-lift-flow.md), consider the
first positive return from a binary row e to any binary row f. Write
T for its duration.

**Theorem.** For every dyadic r>=2 and each 0<=j<r-1 there are at
least 2^(2r-j-1) distinct prescribed sources, with d=64r, satisfying

    T=14,    h(e)=d-32j,    h(f)=d/2+28.                      (1)

Both rows have full primitive period d. Taking j=0 gives an order
loss within 28 of d/2. For j=1 and r>=4 even the source has two
incoming binary returns, since its weight is even.

## Why this bound matters

A bound h(e)-h(f)<=C T on the binary returns occurring in the
all-one inverse tree would give d_t=O(t+1) for the physical
[bulk periods](erasure-bulk.md). To see this, iterate the aligned
flow forward to the all-one physical row, which is the zero binary
word. All steps before the first binary hit preserve the period
except possibly the hit itself. Nonbinary rows have unique
predecessors and binary rows have at most two, so the first binary
hit can reduce period by at most two. Indeed the shift by the
smaller period permutes the preimages.

Thus starting at primitive physical width d_t>4, the first binary
word has primitive period at least d_t/4 in boxes. Its order,
measured on the full dyadic box ring, exceeds d_t/8. This follows
by using the corresponding power-of-two shift for each smaller
period. Telescoping the proposed bound to zero gives the claim.

A linear period bound would in turn strengthen the
[uniform erasure delay](clock-lift-growth.md) to
H_n-n=Omega(sqrt(n)). In that proof the most recent doubling
level is at most 2I ticks past the fixed window by the head
formula there. Hence the final visible period d would be O(I+1),
including the case of no subsequent doubling. The inequalities
m<=2d(u+2) and u+2<=2I+d give m=O((I+1)^2).

Equation (1) precludes the proposed order bound on unrestricted
binary returns, even if changes of primitive period are excluded.
No claim of all-one ancestry is made for these words. A bound on
the actual all-one tree could still exploit that restriction.

## Four interchangeable loops

Read boxes from right to left as in the
[binary transfer](orbit-lift-returns.md). A temporal profile lists
the departure ticks of the box on the right, with multiplicity.
At the common profile

    (0,3,3,3,9,9,13)

there are four closed walks, each of length 32. The two words on
each line give the initial and final bits of those boxes.

    0  01000101110001011110010010010010  10110100001111110011101011101101
    1  00100110111011110010010010010010  10100001110011111101011101101101
    2  01000100110001011110010010010010  10110100001110010011101011101101
    3  00100110001011110010010010010010  10100001110010011101011101101101

This is a finite local certificate. For each line, initialize a
box to (1-a,a) with the next initial bit a, feed the given profile
through the 14 updates and check the resulting (1-b,b) against
the final bit b. Use its departures for the next box. The closing
profile is the initial one. For each intermediate tick 1,...,13
some box in the line has mass different from one. The
[checker](clock_lift_differences.py) does all these tests, so any
nonempty cyclic concatenation has first return 14. Reverse the
words for the index orientation of the direct flow.

## Selecting the blocks

Use the F_2 polynomial of a word in reading order, constant term
first. Work modulo x^d-1=(1+x)^d and put z=x^32. Write v for
multiplicity at x=1 capped at d, so h=d-v. Reversing the reading
order leaves v unchanged. Let E_i,F_i be the two block polynomials
on line i. Direct XOR gives

    E_0+E_1+E_2+E_3 = x^7+x^8+x^9,
    F_0+F_1+F_2+F_3 = 0,     v(F_0+F_1) = 4.                (2)

Choose any two r-bit words C,D and form the two 2r-bit selectors

    A = complement(C) || C,    B = complement(D) || D.

At each position choose block 0,2,3,1 for selector pair 00,10,01,11
respectively. Let W be the pointwise product of A and B. As
polynomials in z, each of A,B has multiplicity r-1 at z=1. Indeed
reducing modulo z^r-1=(1+z)^r gives the all-one polynomial
(1+z)^(r-1). The same reduction of W gives the r-bit word
Y=1+C+D with addition pointwise mod two.

Require Y to have multiplicity j at one. Then the input polynomial
is

    E_0 (1+z)^(2r-1) + (E_0+E_2) A + (E_0+E_3) B
                       + (E_0+E_1+E_2+E_3) W.

Since 1+z=(1+x)^32, its last term has multiplicity 32j by (2),
strictly less than all other terms. The output formula has the
same first three terms with F replacing E and no last term.
Modulo (1+x)^(32r) it is exactly

    (F_2+F_3) (1+x)^(32(r-1)).

Its multiplicity is 32r-28 by (2), proving (1). There are
2^(r-j-1) choices of Y by the binary factorization at one and
2^r choices of C, with D determined. The initial block words are
distinct, hence so are all labelled sources.

Run `python -m unittest test_clock_lift_differences` for the
profile checks, direct cyclic differences, all masks through
256 boxes and larger algebraic controls.
