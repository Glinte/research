# A triangular local map for insertion of a singleton

Fix t>=1. Let P send t bits through the [singleton queue](queue-cycles.md).
There is a second description on Catalan words of width m=t+1. Write
the prefix heights in reverse order, **including** the final zero but
omitting the initial zero. Thus w_0=0 and 0<=w_i<=w_(i-1)+1.
Define T by keeping the zero and updating every other letter at once.
At i put a=w_i, b=w_(i-1). The new value is

    min(a,b)        if i>=2 and b=w_(i-2)+1,
    b+1-[a=b+1]     otherwise.                                  (1)

**Theorem.** Two explicit maps R from m cells to t bits and L in
the opposite direction satisfy

    R T = P R,               T L = L P,
    L R = T^(t-1),           R L = P^(t-1).                      (2)

The two dynamics have the same cycles with the same periods, and
the times to enter a cycle from corresponding states differ by at
most t-1. All four maps take polynomial time, including on arbitrary
input bits. R need not cover every bit string. The synchronization
delay t-1 in L R is the least possible for this R.

In particular, let U_n=I^n R_n be the [inverse ramp](canonical-ramp-simplex.md)
from the packed root R_n. The final t+1 heights of U_n for n>=t+1
follow T as n increases. Their least eventual period is exactly the
[bulk period](erasure-bulk.md) at horizon t. Thus every such period
can also be read from a one-sided local update with just two preceding
letters, including all of the alternative branches of P by (2).

The [algorithm](height_queue.py) includes arbitrary-time P powers
via T. It can still visit a full cycle and its transient. No
subexponential bound on these sizes is assumed or proved.

## 1. Two maps to shorter observations

Write B(x)=I(x||1), using I for the ordinary inverse. To keep the
last m prefix heights of a longer Catalan word and make them the
heights of a width-m word, keep the last m-1 occupancies and set
the first to give total mass m. Call this projection C_m. In
particular, shortening by one replaces the first two cells a,b
by a+b-1. Then

    T x = C_m B(x).

Indeed apply the [simultaneous height rule](depth-layers.md)
without a ceiling to x||1. In the reversed heights the old left
neighbour, central value and right neighbour are a,b,w_(i-2),
respectively. This gives (1), including the exterior case i=1.
Consequently C_m B=T C_m at every width at least m.

For R, run [reverse erasure](reverse-erasure.md) M for t steps.
At a terminal one, emit 1 and drop that cell. Otherwise emit 0
and take I. Only the last t+1 heights are needed for these t bits.
Indeed at a drop discard the final height, and at I the radius-one
update loses at most one known height on the left. Equivalently
the last t occupancies suffice. This also applies to a starting
word of width t, using its initial zero height. Use R_s when taking
s bits instead.

Write E_j=D_j A_j^j=I_j^j D_j for the erasure involution, with D
the particle reflection. Then R_s(x) is the s-bit ordinary deletion
record of E x. Also E(x||1)=B(E x), by M E=E G applied to
B(x), whose forward sweep ends in a one, and involutivity.
Inserting a singleton on the right feeds the old deletion record
through P, so

    R_t B = P R_t.

This proves R T=P R and the assertion about the U_n, since E U_n=O_n.
The cycle assertion follows on using both powers in (2). For example
R is injective on the union of cycles by L R, and it covers every
cyclic bit word by R L.

## 2. Storing both sides of a queue

For a bit string b construct Z(b) from empty in reading order.
On 0 apply B, and on 1 prepend a singleton. This gives a Catalan
word of width |b|. Two useful identities hold.

* If the reverse erasure bits of x begin with b, then

      B^(number of zeros in b) x = M^|b| x || Z(b).              (3)

  A pop just moves a singleton across the cut. For a zero the
  left factor ends in zero, so applying B acts there by I and
  on the right by B independently.

* Start the driven erasure queue at O_N, including N=0. Feed
  **arbitrary** b, obtaining output c=P^N b and final queue q.
  Then

      B^|q| Z(b) = E(q) || Z(c).                               (4)

Here is a proof of (4). First note the following insertion rule at
a balanced cut, with |q|=l.

    B^l z = E(q) || w     implies
    B^l (1||z) = E(1||q) || w.                                (5)

To see this, on any word v of width at least j put

    H_j(v) = I^j (1 || A^j v).

Only the first j entries of v participate, and the output is their
width-(j+1) result followed by the unchanged suffix. This holds for
j=0. In H_(j+1)(v)=I H_j(A v), split A after the first j gates.
The first j outputs are known from j+1 entries of v. The inverse
on the remaining suffix first undoes the rest of A, then finishes
on the enlarged prefix. This proves the claim inductively. Since
H_j therefore respects an append, the same recursion gives

    B^j (1||z) = H_j(B^j z).

Finally H_l(E q)=I^l(1||D q)=E(1||q) by
D(1||q)=A(1||D q), a consequence of [creation and leading
zeros](family-reversal.md). This proves (5).

For (4) start with B^N(empty)=E(O_N). Suppose the next input bit
is a and set u=1^a||q. By (5) if a=1, or by just applying the
definition if a=0, we have

    B^|q| (1^a || Z(b)) = E(u) || Z(c).

If the output bit is one, E(u) ends in one. Move it to the right,
giving E(G u) || Z(c||1). Otherwise apply one more B, giving
E(G u) || Z(c||0) by the zero separator. Here G is ordinary
forward erasure. The new exponent on Z(b||a) is |q|+a minus
the output bit, exactly the new queue length. This proves (4).

## 3. The delayed inverse

Write p for the number of ones of b, and U_0 for empty. If p>0
take the last t occupancies of

    y = B^(p-1) Z(b)

and supply a first cell to give total width and mass t+1. When
p=1 this just prepends a one. This defines L(b). At p=0 instead set

    L(b) = (2,0) || U_(t-1).                                 (6)

When b=R(x), (3) shows L(b)=T^(t-1) x. Indeed at p>0 after
t-p applications of B the last t occupancies are Z(b). Each B
thereafter appends one and sees at most one extra cell to the
left for its outputs. Thus those t occupancies determine the
last t at every later time. At p=0 the first t-1 applications
give M^(t-1)x || U_(t-1), with a zero at the end of the left
factor by the final observation. This proves L R.

The same locality shows that T L(b) always has the last t
occupancies of B^p Z(b), using B((2,0)||v)=(1,1)||B(v)
at p=0. Apply (4) for N=1 and write p' for the ones of c=P b.
The final queue has length p+1-p'. If p'>0, (4) and another
p'-1 applications of B give exactly the last t occupancies
defining L(c). If p'=0, the queue ends in zero because its last
output was zero. In (4) apply A and drop the final one to undo
one B. Since A E(q) ends in the same bit as q, its last gate
against U_t does nothing. What remains ends in 0 || U_(t-1)
as required. This proves T L=L P.

To prove R L=P^(t-1) on **every** bit string, first observe
that projecting L(b) one width down gives T L(b without its
last bit), for t>=2. For a last zero this is immediate from B,
including (6). For a last one use the fact that prepending one
before applying any number of B's leaves the last t-1 outputs
unchanged when the original width was t-1. Again this covers
a prefix of all zeros. Thus by induction the first t-1 bits
agree, with t=1 immediate from the definition.

If p=0, the word (6) has the same t bits as U_(t-1), padding after
extinction by zeros. Indeed up to the first zero bit, pops preserve
the extra (2,0) on the left. When the first hold occurs it acts
independently there because of the separating zero. The remaining
bits are within the known right suffix by locality. If all t-1
cells were popped the extra final bit is zero. This proves the
claim since E U_(t-1)=O_(t-1).

For p>0 apply (4) with N=t-1, so c=P^(t-1)b and

    B^(t-p') y = E(q) || Z(c).

Use (3) with the already proved t-1 bits of y. If c ends in one
the B exponent is exactly t-p', so the next bit must be one by
the extra singleton in Z(c). Otherwise undo one B on the last
display. As above, A E(q) ends in zero and the remaining right
word is Z(c without its final bit). The next bit must be zero.
This completes (2).

## 4. Sharpness

At m>=3 compare the packed root and

    (m-1) || 0^(m-3) || (1,0).

Both R records are all zero. In the inverse ramp to time m-3
the moving pile cannot reach the penultimate singleton. The last
three cells at that time are (3,0,0) and (2,1,0), respectively.
One more inverse sweep still ends in zero in both cases. By (3)
the two T states at time m-3 consist of precisely those triples
followed by U_(m-3). They differ, proving sharpness.

Run `python -m unittest test_height_queue`. Tests include the
two delayed inverses through width nine and through ten input bits,
(4) on all six-bit drives at eight initial widths, and the sharp
pair through width 38.
