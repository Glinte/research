# A shift register inside driven ordinary sweeps

Consider an ordinary ascending sweep A on a list of nonnegative
occupancies, with a cut just before a nonempty suffix. The gate
across the cut does one of three things to that suffix, which then
sweeps internally.

* P increments its head before A.
* Z applies A unchanged.
* D extracts its head as an output, replaces it by zero and applies A.

Thus the letters correspond to incoming gate values at least two,
zero and one respectively. Write commands in chronological order.
A block Q(k) consists of k copies of P, then Z and D, with k>=1.
The suffix starts and ends a block in the form (0,x), where x may
be empty.

**Results.** A block pops a positive shift register of fixed length
and appends one number. The residual word determines that number and
evolves independently of the register. If there is no residual, each
input k gets pulled out exactly one register length later. If the
inputs are ones and twos, even with arbitrary initial residual the
endpoint and total output reduce to at most two strictly smaller
autonomous A powers, plus simple operations on the input word. A
double zero in the residual eventually gives a physical separator
that works even between block boundaries.

The [algorithm](../../../pulse_lift_register.py) accepts an explicit word
of ones and twos with a binary repeat count. It charges the ordinary
powers, which can still be expensive. The results address controlled
segments. An entire canonical lap has no given partition into such
segments, and the number of segments required is uncontrolled.

## 1. Register coordinates and one-block update

On nonempty x set

    J x = A(x[1:]).

Take the heads of x, J x, J^2 x, ... until meeting a zero or an
empty word. Denote the positive list collected by w, its length by
h, and the remaining word J^h x by u. This is a mass-preserving
change of coordinates. To decode, start at u and, for each entry of
w from right to left, apply I=A^(-1) to the current list and prepend
that entry.

Under Q(k), replace u by u' and form a positive symbol c as follows.

* For empty u use u'=u and c=k.
* For u=(0,z) put

      v = P^(k-1) (0,A z),
      c = 1+v[0],
      u' = (0,A^2(v[1:])).

The D output is the first entry of w||(c), and the rest of that
concatenation is the next register. In particular h stays fixed.
Across any sequence of blocks the ordered outputs followed by the
final register equal the initial register followed by the symbols c.

For the proof, let E_k(x) be the row just after Z. Then Q(k)
outputs the head of E_k and leaves (0,J E_k). At x empty, the head
is k and the tail empty. Otherwise the first P gives

    (1+x[0],0,J x).

Each of the remaining k-1 pushes preserves the head and acts as a
push on the tail. For x[0]=0 this gives (1,v) before Z, hence
(1+v[0],0,J v) after Z. Dropping the head and sweeping gives exactly
u' above. For x[0]>0 the Z step gives

    E_k(x) = (x[0], P^k(0,J x)),
    J E_k(x) = E_k(J x).

The head of the latter is positive. Repeated application through
the h positive entries proves the rule. This argument also evaluates
P^a(0,y) for arbitrary binary a without a steps. While a and the
length are positive, emit 1+y[0], replace y by J y and decrease a
by one. Finish by (a,y) when either is exhausted.

## 2. Batching arbitrary products on two labels

For empty u or u=(0) the residual is constant and c=k. Otherwise
write u=(0,z) with z nonempty. The update specializes to

    k=1     c=1,             u'=(0,A^3 z),
    k=2     c=2+(A z)[0],   u'=(0,0,A^3((A z)[1:])).

In particular, once u=(0,0,Y), every subsequent k in {1,2} gives
c=k and u'=(0,0,A^(k+2) Y). This follows by applying the two lines
with z=(0,Y).

Let b be the number of initial ones, taking the entire sequence
if no two occurs. Compute A^(3b) z. If there is a first two,
apply A once more, calling the result a. The only possible change
to the injection stream from the input word is a bonus a[0] at that
two. If the remaining inputs have total block length t, the final
residual is

    (0,0,A^(3+t)(a[1:])).

For the final register take the last h entries of the initial register
followed by this corrected input stream. Total D output equals total
input k plus initial mass minus final mass. No traversal of a binary
repeat count is needed in these operations.

For x of length m and a nonempty explicit word of length l repeated
N times, setup and final decoding use O(m²+l) arithmetic work plus
at most two powers of widths strictly less than m. Arithmetic uses
O(log(2+sum x+m+l+N)) bits per integer. For a requested power on
length d>=2, mass M and exponent s, the implementation performs at
most

    min(s, 2 binomial(M+d-1,d-1))

sweeps of length d. It stops upon reaching the exponent or finding
a return, then replays the remainder if needed. This is a finite
bound since A permutes the given compositions. Length zero and one
need no work. All-positive registers and residuals of length one
avoid both powers entirely.

## 3. Linear decoding against one zero

Let X(w) decode the pair (w,(0)) for an arbitrary positive register.
Write r=|w|, index w from one and, when nonempty, put c=w_r. Then

    r=0         X=(0)
    r=1         X=(c,0)
    2<=r<=c+1   X=(w_1,w_2+1,...,w_(r-1)+1,1,c-r+1)
    r>=c+2      X=(w_1,w_2+1,...,w_(c+1)+1,0)
                    || X(w_(c+2),...,w_(r-1)).

There is an empty middle list in the third case when r=2. The last
case consumes one label from the right and c+1 from the left. Hence
this decoding takes linear work. It also shows that X ends in at most
one whenever all labels belong to {1,2}.

To verify, use X(w)=w_1||I X(w_2,...,w_r). The inverse pair gate
ignores a zero left input, sends (a,0) to (1,a-1) for a positive,
and sends a positive pair to (a+1,b-1). At r=2 the pair (c,0)
gives the claimed row. Up to r=c+1 the rightmost pair is then
positive, so the inverse sweep reduces the last cell by one and
carries the increment left. At r=c+2 the last pair is (1,0),
unchanged, and the preceding pair leaves a zero in the penultimate
cell. This starts the last formula with empty recursive input.

For r>c+2 the shorter row begins

    (w_2,w_3+1,...,w_(c+2)+1,0)

before its recursive part. I sweeps that part independently and
leaves the separating zero on its left unchanged at their joint
gate. The pair (w_(c+2)+1,0) becomes (1,w_(c+2)), the next pair
leaves a zero, and the increment propagates to w_2. The new suffix
begins with w_(c+2) followed by the inverse sweep of the old
recursive part. By definition this is the new recursive part.

## 4. A physical separator during every tick

Suppose w has labels in {1,2} and u=(0,0,Y). Then x itself is

    X(w) || (0) || I^h Y.                                      (1)

Indeed at every decoding step the left piece ends in at most one by
Section 3. The inverse sweep ignores the separator on the left of
the right piece, and acting against the separator on the right of
the left piece preserves it since both (0,0) and (1,0) are fixed.
This proves (1) by induction on h.

At any tick of Q(1) or Q(2), the zero between the two pieces in
(1) remains zero and the right piece just sweeps by A. To see the
pushes directly, the left piece including the extra initial zero
is (0,X(w)). Each push, until w is exhausted, adds another entry
1+w_i before a zero and leaves X of the remaining labels behind it.
This follows from J X(w)=X(w_2,...,w_h) when h>0. If w runs out,
there are two zeros at the end of the left piece, which can take
up to two more pushes without reaching the separator. These
computations on the left use no crossing of the separator. Indeed
the displayed formula for one push only sweeps the tail after its
first entry, and the corresponding J computation in (1) preserves
the separator. On (0,0) one or two pushes give (1,0) and (1,1).

For h>0 the Z step gives w_1 followed by k pushes on
(0,X(w_2,...,w_h)), as in Section 1. The same calculation applies.
For h=0, Z gives (k,0) before the separator. Finally D returns to
the form (1) by Sections 1 and 2, with Y advanced by k+2. Its
last internal gate at the separator must have left the right piece
autonomous. More explicitly, on the truncated suffix ending at the
separator, the block formula returns a zero there. This computation
up to that zero is unchanged with any right piece, so the next gate
is idle.

Thus after a first two makes the residual begin with two zeros,
at most h further inputs of one or two suffice to ensure (1).
The possible exceptional symbol at that first two has been flushed.
This provides a time interval of exact autonomous evolution for a
literal subrow, including all observations there.

Run `python -m unittest pulse_lift_register_tests`. The checks include
single blocks on arbitrary small lists, powered binary-label words,
500-bit input parameters, and comparison of both decoding formulas
with direct inverse sweeps.
