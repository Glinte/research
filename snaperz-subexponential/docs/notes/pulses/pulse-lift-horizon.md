# Exponential rank for a packed return after linearly many choices

Use m particle positions with threshold one, the ordinary sweep F
and the sweep H clamped at the current last position. Start from the
packed word R of m zeros. For a string of choices read the letters
from left to right. Ask for the **one bit** indicating that the result
is R.

**Theorem.** Take any T>=3 and m>=2T+2. Make a matrix with rows indexed
by control strings of length m+2T-3 and columns indexed by subsequent
strings of length m+T-1. Enter one when their concatenation returns
R to R, zero otherwise. Over every field its rank is at least

    c(T) = number of ordered compositions of T into threes and fours.

For the test that the last two particles coincide, the same bound
holds with column length just T+1. In both tests the initial state,
total time and split are fixed. In particular with T=floor((m-2)/2)
the horizon is less than 7m/2 and the rank is exponential in m.
Indeed c(0)=1, c(t)=c(t-3)+c(t-4) for t>0 with negative terms zero,
and c(t)=Theta(lambda^t) for lambda>1 satisfying lambda^4=lambda+1.
For the latter bound, c(t)/lambda^t is a weighted average of the
two preceding ratios, and all four ratios at t=6,...,9 are positive.

This rules out subexponential width in exact linear models of these
controlled tests even if transitions vary with time and are designed
for a single horizon. At the split the two sides would factor the
matrix through that width. The same applies to a polynomial final
readout of fixed degree, by carrying all monomials through that degree.
The earlier [common-feature result](pulse-lift-span.md) allows general
decoders but needs dynamics on the whole basin for unrestricted times.

The choices F and H describe the projection of a larger ordinary
sweep when the next particle is separated or tied. Here the control
word is an **input**. The theorem does not require that all such words
are generated on a canonical orbit, and gives no lower bound for
computing the period from width alone. A literal simulation of one
of the strings uses polynomial time.

The [constructor](../../../pulse_lift_horizon.py) produces each row witness
in O(m²) arithmetic work, with no cycle search. A signed combination
of columns gives a diagonal matrix on the witnesses. Its formal
description has O(m) letters, although the full expansion can have
exponentially many terms.

## 1. Prescribing a sequence of ordinary tie returns

Fix a composition d=(d_1,...,d_r) of T. Call equality of the last
two positions a tie. Construct a middle point X_d from the following
binary string of length T. Substitute

    3 -> 1,          4 -> 01

and append 2r more ones. Denote the resulting bits by b_1,...,b_T
and put l_t=sum_(j>t) b_j, so l_0=3r and l_T=0.

Start at x_T=R. Working backwards from t=T to 1, set

    x_(t-1) = F_(l_(t-1))^(-1) x_t,

where the subscript gives the [finite right wall](pulse-lift-extension.md).
Set X_d=x_0. Section 2 proves all of the following facts.

* The last position of x_t is l_t, so x_t=H^t X_d.
* X_d ends with at least T+1 equal positions.
* A string of exactly m+2T-3 choices reaches X_d from R.

The claim about **ordinary** steps from X_d is that its successive
positive tie-return durations through time T are given by substituting

    3 -> (3),        4 -> (2,2).                              (1)

Moreover y=F^T X_d has m-T initial zeros, then the r blocks

    (3j-1, (3j) repeated d_j-1 times),            j=1,...,r.  (2)

To prove this, after t ordinary steps the last t positions form a
list v_t, initially empty. The preceding rank still ends at l_t,
and through time T the entire earlier prefix agrees with x_t.
Indeed in a clamped run duplicates at the right stay tied and their
deletion gives the shorter clamped run. In the ordinary run each
step can lose just one such duplicate from the common prefix,
because a rank reads only one old neighbor on the right. Consequently
the update on the growing list is elementary. Put two copies of l_t
before v_t. Update the first copy to l_(t+1) by prescription, then
update the remaining ranks by F with a free right end. These remaining
ranks are v_(t+1). The actual last rank is well below its upper
bound since it starts at 3r<=T and advances by at most one per tick.

Here is a block calculation for this update. Remove the first input
symbol 1 or the first two 01, of length e=1 or 2. Let L=e+2, so the
removed symbol group represents a part of length L. For the shortened
bit string put r_t=l_(t+e) and let w_t be its list starting empty.
Then whenever t+L<=T,

    v_(t+L) = (r_(t+1)+1, (r_t+1) repeated L-1 times)
              || (w_t+1),                                    (3)

with one added to each position of w_t. The full left boundary
there is r_(t+2).

For the first part 3, v_1=(l_0+1), v_2=(l_1+1,l_0+1), and
v_3=(l_2+1,l_1+1,l_1+1). For the first part 4 the first two
lists are (l_0+1) and (l_0+1,l_0+1). The third is
(l_2+1,l_1+1,l_1+2), and the fourth is
(l_3+1,l_2+1,l_2+1,l_2+1). This proves (3) at t=0 and the
tie assertions up to L.

For the induction, the new first entry becomes r_(t+2)+1. The old
first entry has left gap one or two, so it copies this new value
or stays, in both cases giving r_(t+1)+1. All further old entries
in the leading block except its last copy to that same value.
The last old entry rises to r_t+2. Indeed the first entry of w_t,
when present, is r_(t-1)+1>r_t by the update at its own left
boundary. Thus the remaining calculation is exactly the update for
w shifted by one, proving (3).

At times t>=1 the terminal tie in (3) agrees with the tie in the
shorter calculation, including t=1 with no tie. Repeated application
therefore gives (1). For (2), after removing e bits, the first
T-L steps of the shorter calculation use the string for the remaining
composition, with all its l values shifted up by two because of the
two extra ones at the end. At t=T-L in (3) one has r_t=2 and
r_(t+1)=1. Thus the leading block is (2,3,...,3), and the remaining
list is exactly the shorter endpoint shifted up by three.

## 2. Building the rows from packed

It is useful here to write positions as a list of site occupancies.
A finite wall at site l makes F the decreasing order of forward
site gates through that site. Its inverse C uses inverse gates in
increasing order. This is the unit-threshold
[particle rule](../../../fuss-sweep.md) with precisely those sites available.

Write a for the occupancies strictly before the last occupied site,
and keep the remaining mass as a separate positive pile. Define rho(a)
to be C a with its last entry increased by one if positive, leaving
the empty word empty. At an inverse step of the construction,

    a -> rho(a) || (1)^(b_t).                               (4)

Indeed the final inverse gate against a positive pile gives an extra
unit to the preceding site if it is positive. For b_t=1 the additional
gate against zero then leaves one at the old end and passes the
remaining pile on. This costs at most two units of the separate pile
per step. Starting with m>=2T+2 ensures its positivity throughout,
proving the last-position and clamped-run assertions.

For a sharper count and a path from R, use the
[packet eroder](pulse-lift-packets.md) D, applying C and deleting
a positive final site. Say that a word of width j>=2 has form A_j
when its packet times are

    2,4,...,2j-2,2j-1

with respective sizes c_1,...,c_(j-1),1 where c_(j-1)>=2.
Form B_j has all times one tick earlier with the same size condition.
We use just these rules.

* rho(A_j) has form B_j with unchanged sizes. The first C output
  ends in zero.
* For j>=3, rho(B_j) also has form B_j, with c_1 increased by one.
  Indeed rho(a)=D(a)||(c_1+1), and D(a) emits nothing at its
  next step. The new terminal pile is emitted immediately, leaving
  the rest of the original stream.
* Appending one to B_j gives A_(j+1). By packet coupling, drive the
  singleton by the B_j packet sizes, with zero at empty ticks.
  Each pair of inputs c,0 changes the singleton to (c+1,0), then
  emits c and returns to a singleton. The last two inputs are c,1
  with c>=2. At the second input C gives (2,1,c-1), emitting c-1.
  The remainder (2,1) emits 2 and 1 two and three ticks later.
  This is the required form.

The first two reversed ones from (4) give (2,1) of form A_2.
Further single ones produce successive A forms. Processing one
substitution group backwards gives A for part 3 and B for part 4,
by the three rules above. Any B form used as input has width at
least three. At the end the width is 3r and the form is A or B
according to the first part. The mass minus width begins at one
in A_2. It increases by one only when a B form is used for the next
addition. Thus the final mass is at most 3r+1+#(parts equal to 4),
which is T+1. The final pile has size at least T+1.

By the [packet distance formula](pulse-lift-packets.md#2-every-level-of-the-shortest-controlled-path)
the shortest controlled distance to X_d equals m-1 plus the lifetime
of a less its last packet size. This gives exactly

    m+6r-3-[d_1=4] <= m+2T-3.

A path is obtained by iterating the inverse clamped sweep to packed
and reading the steps in reverse. Each reversed step uses H when
its last position stays the same and F when it rises. Pad at the
start by H at packed to reach the common row length.

## 3. Packing a dense list

Let h be the first time to packed under H. For arbitrary positive
a,C and an arbitrary list of integers d_j>=3,

    h((a,d_1,...,d_k,C)) = a + sum_j d_j                    (5)

in occupancy notation with trailing zeros omitted. This also applies
when k=0. Unlike the controlled distance used in Section 2, this is
distance from the state to packed.

For the proof, do a decreasing sweep of the sites through the last
positive one at each tick. The last pile need only be known to be
positive. If its left neighbor is one it absorbs the pile and takes
its place as the terminal. The result is independent of the pile
size as long as we omit this new rightmost site. In the initial
dense row every site before the last and above one sends a unit to
its right. Until the head reaches one, only the head and terminal
change. Thus it suffices to start with head one.

For k>0, the head takes value d_j at times

    t_j = 1 + sum_(i<j) d_i,

decreasing by one per tick in between. To prove this assertion,
describe the rest of the nonterminal row by the remaining labels
d_(j+1),...,d_k with extra cells inserted in the gaps. A gap indexed
by h lies after label h, allowing h=j at the left and h=k at the
right. At time t_j<=t<t_(j+1), where t_(k+1)=1+sum_i d_i,
each i<=j contributes one extra cell at gap

    i + floor((t-t_i)/2),

omitting it beyond gap k. The cell is zero at even age t-t_i and
one at odd age. Lower a label by one if immediately preceded by an
extra one. All resulting labels are still at least two.

The spacing t_(i+1)-t_i>=3 makes earlier extra cells weakly farther
right. The only possible shared gap contains a zero followed by a
one. Indeed equality in the gap formula for consecutive indices
requires spacing three and the older cell at odd age. When the head
is one, every extra cell has passed the gap immediately after the
head, since the latest age is then at least two.

Here are all changes in one descending sweep.

* Each extra zero receives one unit from its left. That neighbor
  is a label, or a head greater than one.
* An extra one before label d finds value d-2 after that label
  has sent a unit to the right. It absorbs d-2 and leaves zero in
  the label's old place. The restored label is d, discounted to d-1
  if preceded by an extra zero. Thus the extra cell advances one
  gap and becomes zero. An extra one at the end instead absorbs
  the terminal and drops from the list.
* A label with no preceding extra one sends a unit and receives
  one unless preceded by a zero or the head at one. In the latter
  case the head absorbs the reduced label, becomes d and creates
  the next extra zero. If the head is one and no labels remain,
  there are no extra cells left and the terminal is absorbed.

These rules initialize the description at t_1 and preserve it with
the specified head countdown. The final absorption is at t_(k+1),
giving (5).

## 4. Distinguishing the two last choices by a packed return

For y of (2) put a=m-T, b_j=d_j-1. Its occupancy row starts with a,
followed by triples (0,1,b_j). One sweep gives

    F y = (a-1) || (1,b_1,0) || ... || (1,b_r,0) || (1),
    H y = (a-1) || (1,b_1,0) || ... || (1,b_(r-1),0) || (1,d_r).

The difference is the action of the final pile against trailing zero
in the first case. Each b_j>=2 except where it has already been
absorbed as indicated.

For a general row with head A, some initial dense labels at least
three, k more triples (1,b,0) with b>=2 each, and a final tail
(C) or (1,C), use 2k+1 clamped sweeps. Provided A>=2k+2 they
convert the k triples to k dense labels b+1 and leave just one
terminal after them. The head has decreased by 2k+1. To check this,
two sweeps convert the first triple to its label. In the first sweep
each (1,b,0) becomes (b,0,1) before taking an incoming unit on its
first cell. Only the leading triple gets that unit from the dense
left part. Hence its new label b+1 is followed by a zero, then the
remaining triples and an extra one preceding the terminal. The
second sweep puts one into the zero and moves all remaining
triples as before without the leading increment. The remaining
triples are now back in place with a one before the terminal,
also when there were no further triples. This proves the two-tick
rule. One final sweep merges a trailing one if present.

Here a-1>=2r+2, so the conversion and (5) apply to both choices.
The conversion time cancels the loss in head size exactly, giving

    h(F y) = m-1,                h(H y) = m-1-d_r.               (6)

It follows that H^(m-2) distinguishes the two alternatives by
packing only the second.

## 5. Selecting the duration sequence with signed columns

Use input columns for the linearizations of the maps. Write A=F,
B=H at width m, and G for clamping at width m-1. Let J append a
copy of the final rank, and let P remove it on tied states and give
the zero vector on other states. Set

    D = A J - J G,           Delta = A-B = D P.

Only a tie distinguishes the two sweeps. On such an input B J=J G,
and A breaks the tie. Thus P A J=0, P J=I and Delta D=-D G.
Let U_j=P A^j J for j=2,3. Each is the partial permutation following
the first positive ordinary tie return when its length equals j.
There is no possible earlier positive return and subsequent return
in either duration because each requires at least two ticks.

The two homogeneous operators

    V_2 = Delta A,          V_3 = Delta A B

satisfy V_j D=D U_j. Indeed P A D=U_2, P A² D=U_3-U_2 G,
and substituting B=A-Delta gives both identities. This small part
of the [lifting argument](pulse-lift-span.md) needs no permutation
inverse or unbounded power.

Given a target composition e of T, translate it to the duration list
j_1,...,j_l of (1). Use the formal column operator

    V_(j_l) ... V_(j_1) Delta.                               (7)

Every expanded term has exactly T+1 letters. On X_d the result
vanishes unless the list is a prefix of its successive return
durations. Since both lists sum to T, the prefix must be the full
list. The code is injective, so this occurs precisely for d=e.
In that case (7) gives the state vector of F y minus that of H y.

The final tie test gives -1 on this difference, as does the packed
test after the extra m-2 letters H of (6). The row witnesses from
Section 2 and signed columns therefore give a negative identity of
order c(T) in either case. Taking linear combinations cannot raise
rank, proving the theorem over every field.

Run `python -m unittest pulse_lift_horizon_tests`. Checks include
all compositions with up to six parts at two widths each, independent
packet times and controlled distances, dense lists with up to four
intermediate labels in 3,...,5, and literal signed expansions against
every row and column through T=12.
