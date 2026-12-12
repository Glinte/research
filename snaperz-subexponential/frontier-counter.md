# An exponential ordinary period from a ternary counter

**Theorem.** For each integer r>=1 the ordinary Snaperz sweep has a
Catalan state of mass equal to its width with

    width              n = 14594064130 r - 206,
    primitive period   P = 43646433634 (r+1) 3^r,
    head-one returns   R = 214 · 67879368 (r+1) 3^r,
    terminal occupancy identically zero,
    maximum occupancy at most eight throughout the cycle.

In particular log P=Omega(n). The input has a
[compressed construction](frontier_counter.py) and the exact
primitive period is available by arithmetic in polynomial bit cost
in r. The cycle is silent, so this is a worst-case lower bound on
the period in the balanced Catalan shell. The packed-root counting
problem remains separate.

The proof first exhibits a triangular update of r trits with a
single cycle on all 3^r inputs. Then a finite program in the ordinary
sweep realizes this update. The large constants in the theorem come
from fixed runs of zeros. The verification uses only ordinary sweeps
on at most nine sites.

## 1. A triangular ternary counter

Let # be a fourth symbol. Define a permutation f_c of the alphabet
for each possible left input c. The fourth symbol is fixed by all
four permutations. For a trit x, put

    f_c(x) = x+1 modulo 3        for c=0 or #,
             2-x                 for c=1 or 2.

Starting with c=#, read the trits from left to right. At each trit
x write f_c(x) and use that new trit as the next c.

**Lemma.** One such pass is a single cycle on all 3^r trit vectors.

For the proof use the cyclic word of successive outputs at one
position, one letter per pass. We prove inductively for the first
i positions that the joint period is p=3^i, and that over these p
passes the output word w at position i has the following properties.

* Each trit occurs p/3 times.
* Every 2 is followed by 0, and every 0 is preceded by 2.
* Exactly one cyclic run of 1 has odd length.

At i=1 the word is 120 up to rotation. Suppose the claim holds.
On the next trit the p successive updates are a product of the
translation T(x)=x+1 modulo three for each 0, and the reflection
S(x)=2-x for each other symbol of w.

Consecutive zeros in w have the form 0, then k ones, then 2, then
the next 0, with k>=0. Thus the product between the corresponding
translations is S^(k+1), the identity in precisely one interval
and S in all the others. Rotate w to start at the zero following
that unique interval. There are an odd number p/3 of translations.
The intervening reflections alternate the signs of the translations,
since STS=T^(-1). The total number of reflections is even and the
net translation has size one modulo three. Other rotations conjugate
this nontrivial translation, so every phase gives a three-cycle.

It follows that the joint period of the first i+1 positions
is 3p. At each fixed phase modulo p the new trit takes all three
values once in these 3p steps. This proves the equal counts.
Both T and S take 2 to 0, and neither takes any other trit to 0,
proving the second property.

For the third property consider any occurrence of 0 in w. In
exactly one of its three copies, the new output just after this
update is 1. This starts a run of 1, since T sends 0 to 1.
The run persists until the next 0 in the control word, because
S fixes 1 and T sends 1 to 2. These are all the runs of 1,
since S cannot start one. Their lengths are therefore exactly
the distances k+2 between successive zeros of w, once each.
Only one is odd. This completes the induction. In particular
the orbit has as many states as there are trit vectors.

## 2. A circular queue implementing a pass

Hold a controller c and a queue of r symbols. At one step read
the first symbol x, append the old controller c, and set the
controller to f_c(x). Start with controller # and r zeros.
In the circular list consisting of the controller and the queue,
the unique # advances by one position backwards at each step.
It returns to the controller precisely every r+1 steps. These
r+1 steps perform one pass from Section 1 on the queue. Thus
the primitive period at this scale is (r+1) 3^r steps.

## 3. Implement a symbol with ordinary sweeps

We use the [active scans](frontier-unary.md#2-a-finite-ordinary-implementation)
at spacing k=213, so h=2+3k=641. For a physical controller
shape Z suppress its trailing zeros. For one queue letter a in
{0,1,2}, use the local rule

    y = A^642 J^a(0 || Z),        output = y_0,
    new Z = A(y[1:]).

Here A is the ordinary sweep and J adds one to the first coordinate
before sweeping. Each scan costs 643+a ordinary sweeps and 214
head-one returns. A zero letter outputs zero and acts on Z by
A^643. This makes even a long run of zeros cheap to check.

Use four physical shapes and two bits u,v for the four symbols.

| Symbol | Z | u | v |
| --- | --- | --- | --- |
| 0 | 1400011 | 0 | 1 |
| 1 | 20401 | 0 | 0 |
| 2 | 31021 | 1 | 0 |
| # | 240001 | 1 | 1 |

A string in the Z column lists individual site occupancies.
For the symbol x with bits u,v define W_x to have the following
eight positive letters in this order.

    1+u, 2-u, 1, 1, 1, 1+v, 2-v, 1

Directly after each positive letter put a run of zeros. Use these
eight lengths respectively.

    1347892, 64399, 44689, 23122, 395944, 65949970, 2399, 50945

All W_x have length D=67879368 and mass ten.

**Finite identity.** Starting with Z_c and reading W_x, the
output letters form W_c and the final controller is Z_(f_c(x)).

The following table gives the final controller symbols. Every row
emits the word for its initial controller, independently of the
column.

| c &bsol; x | 0 | 1 | 2 | # |
| --- | --- | --- | --- | --- |
| 0 | 1 | 2 | 0 | # |
| 1 | 2 | 1 | 0 | # |
| 2 | 2 | 1 | 0 | # |
| # | 1 | 2 | 0 | # |

Here is a bounded algorithm for verifying the identity, implemented
by [verify](frontier_counter.py). In each of the sixteen cases
start from the displayed shape. For each of the eight letters a
and corresponding zero-run length j perform the following.

1. Pad Z with zeros to its own mass t. Check the Catalan prefix
   inequalities. On t+a sites start with (0,Z) and a-1 extra
   zeros, then perform a injections J.
2. Check the result is Catalan on its mass t+a<=9. Apply A^642,
   record its first letter, drop this letter and sweep the rest
   once. Suppress trailing zeros.
3. Check the resulting shape is Catalan on its mass between six
   and eight. Apply A^(643 j) at that width and suppress trailing
   zeros again.

For each power of A find the return by iterating at most 500
ordinary sweeps and use the exponent modulo the return.
Check during the period search that no site takes a value above
eight, even on a nine-site local orbit. Check the eight recorded letters equal those of W_c and check equality
of the final shape with the table entry. These finite operations
suffice because the last site of a Catalan block of its own mass
is at most one. Appending zeros commutes with the ordinary sweep
and its inverse on such a block. During a zero run the shape stays
Catalan on the same mass.

## 4. Initial state, balance and occupancy

Here are the exact [section coordinates](frontier-rotation.md).
Put K(a || v)=a || I K(v), K(empty)=empty, with I the inverse
sweep. For any code w the physical state is (1,w_0+1) followed
by I K(w[1:]). For the initial state put

    m = rD-1,              d = m+10r+6.

Take the letter queue W_0 repeated r times, written x_0,...,x_m.
Pad Z_# to length d and take the code

    w = (2+x_0,1^213, ..., 2+x_(m-1),1^213,
         0, x_m, K^(-1) Z_#).

Thus the active prefix consists of m groups. The single zero
immediately after these groups stays fixed. The residual begins
with x_m and has d further entries. In particular the physical
width and mass are

    n = 214m + d + 3 = 215m + 10r + 9.

The code prefixes through x_m have mass at least their length.
The final d entries form a Catalan block of mass seven followed
by zeros since K^(-1) preserves those prefix inequalities and
the appended zeros. Consequently every code prefix has deficit
at most one, the final deficit. These shifted prefix bounds are
preserved by decoding. Indeed a gate that decreases a prefix
by one has left input at least two, hence the prefix had surplus
at least one over its bound before the decrease. The inverse
also preserves the bounds by finiteness of the fixed-mass shell.
The extra unit at the decoded head covers the deficit of one.
Thus the initial physical word is Catalan.

One active scan shifts the queue left and appends the single-letter
output in Section 3, by the active scan formula. The k inactive
section steps during that scan have code head one, whereas active
boundaries have code head at least two. The configuration at any
active boundary has the displayed form with the current letter queue
and controller Z.

For the occupancy bound apply the [site-by-site retiming](frontier-balanced.md#3-silence-and-a-uniform-occupancy-bound)
also used for the [unary scanner](frontier-unary.md#3-balance-cap-and-period).
At an active boundary the residual triangle is (e,I Z), with
e=x_m<=2 and Z Catalan on its mass t<=8. This triangle is exactly
the y of the preceding scan in Section 3, since e is its output
letter and Z is the sweep of the remaining entries. Thus the
incoming triangle and all of its ordinary shifts are on one of
the checked local orbits. During the inactive steps the triangle
is on the orbit of J^a(0 || Z) for the current scan. For a positive
this is Catalan on at most nine sites. For a zero the leading
zero stays fixed and the rest has mass at most eight. All these
triangles and shifts are supported in the first nine sites and
have entries at most eight. Since d>9, they end in zero.

For clarity, the retimed tests at and after the fixed zero use
these residual shifts and, at active steps, words of the forms

    (1,e+1,J^u(0 || Z))      for 0<=u<=a,
    (e+2,0,A J^a(0 || Z)).

For u<a the injection word has mass at most eight because the
final injected mass is at most nine. For u=a its whole ordinary
orbit has the checked bound of eight. Thus every entry is at
most eight and the final entry always vanishes. The first two physical sites never exceed
six and the remaining tests before the fixed zero never exceed
five. This proves both the cap and silence for the entire cycle.

## 5. Primitivity and cost

A physical return must be at an active boundary by the code head
test. The support pattern of the letter queue rotates by one at
every scan. It has primitive rotation period D, since each symbol
has exactly one longest zero run, at a fixed offset. Thus a return
requires a whole number of symbol steps. The finite identity
makes those steps exactly the circular dynamics of Section 2,
with an injective symbol encoding. The least returning number
of symbol steps is therefore (r+1) 3^r. Each costs 643D+10 sweeps
and 214D head-one returns. This proves the theorem.

```python
from frontier_counter import CounterCycle

x = CounterCycle(20)
assert x.count().period == 43646433634 * 21 * 3**20
assert sum(len(unit)*copies for unit, copies in x.code_parts()) == x.width-1
```

The example keeps the input compressed, using (unit, copies) for
a repeated part of the section code. Run
`python -m unittest test_frontier_counter` for the
[finite identities and tests](test_frontier_counter.py), including
padded triangular checks, the explicit code length and mass, and
the circular counter through nine trits.
