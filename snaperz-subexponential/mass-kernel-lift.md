# An elapsed-time lift across arbitrarily many even wall levels

Use the [even wall](wall-even.md) throughout, with half masses,
half durations and half-sized digits. At a prefix y of cost c
and span s, a low digit w lies in the range from 0 to s-1.
There is an exact way to cross many interactions at a low digit
by solving a **smaller ordinary wall problem on all remaining
digits**. This applies both to the outside edge W and to the
induced outside edge J, including their recursive searches.

For a name x write Qx for its positive mate, c(x) for its cost,
l(x) for its span, S(x) for the sum of its digits, h(x) for its
number of digits and L(x)=M-c(x)+l(x) at half mass M. Take either
e=W on all present names at M or e=J on old names (those with
L>0). Write D(x) for its half duration. Use the orientation

    x -> z=e(x) -> x'=Qz.

Define

    A(x) = 1+h(x)+S(x)+S(Qx)-c(x)+l(x),
    t    = D(x)+L(z),
    d    = t+S(x')-S(x).

Here t is the elapsed half-clock. Both A and d are nonnegative.
The reserve A is independent of M and invariant under Q. Every
step satisfies A(x') <= A(x)+d.

**Lift.** At half mass M+c-1, the name

    (y, w, x),             0 <= w <= s-1-A(x),

has cost c+c(x)-1 and span l(x). Concatenation is intended. Its
positive mate is

    (Qy, s-1-w-A(x), Qx).

Whenever d <= w, the full step at M+c-1 sends it to

    (y, w-d, x').

The two durations D and L agree separately with those at the
smaller wall. The new name still obeys the required reserve.
Every such step has **zero d in the full problem**, since its
digit sum falls by t. In particular, with no remaining digits
one step just decreases w by M and takes M half-ticks.

The condition suffices for the stated lift. A transition outside
these inequalities can still have zero d. At the end of a
certified segment the caller can continue by ordinary wall rules.

## Crossing whole cycles

Form the reduced orbit starting at x. This is a cycle because
both edges are involutions. The partial sums of d never decrease.
They equal the partial sums of t plus the current digit sum minus
S(x). In particular the total over a lap is the positive lap time.
Divide w by this lap time to skip whole laps, then find the longest
affordable prefix by binary search, including any final steps
with d=0. The output digit is w minus the total debit. Summing
D and L separately preserves the two observables.

For the reversed order eQ, first use the displayed positive mate,
perform the same operation there, then take the positive mate of
the result. This charges L at the output instead of the input.
Either choice has the same total on a closed lap. In an ordinary
W lap on a wall of physical width h(x)+2, the positive visits
contribute 2L+1 per step. On the [diagonal J path](wall-even.md)
they contribute L per step, since all its names have cost M.

The [index](mass_kernel_lift.py) pays to build the entire reduced
orbit. With the prefix label supplied, the cost is exp(O(M))
times a polynomial in the address size and clock bit lengths.
Indeed every queried reduced mass is at most M. Its address
encodes an earlier prefix of mass at most 2M and width at most
2M, giving exp(O(M)) possibilities over all the lower widths.
The ordinary wall states have the same bound by compositions, so
edge durations have O(M) bits. A search alternates involutions
without repeating a directed interior state before exiting.
Memoizing all lower requests therefore suffices even with the
full cost of every such search. The arithmetic to divide and
locate a prefix uses polynomial work in addition. This bound is
subexponential in a larger physical width n when M=o(n) and
the input has polynomial bit size. The prefix labels and the
number of necessary exits in a packed computation are additional
costs. No bound controlling both is established here.

## Proof of the lift

For a single outside edge x to z of duration D put

    B_e(x)=1+h(x)+S(x)+S(z)-M-D.

Then d=A(z)-B_e(x). We prove the following properties simultaneously
by the number of digits.

1. A is nonnegative and never decreases upon appending a digit.
2. B_e(x) <= min(A(x),A(z)).
3. The lifted label is as claimed. The corresponding lifted outside
   edge, under the two hypotheses on w, ends at
   (Qy, s-1-w-B_e(x), z), with the original duration D.

The bound on B ensures both the nonnegative debit and the reserve
at the end. The outside edge followed by the positive mate gives
the stated step.

At the empty name A=0 and B=-M. The low digit reflects under Q
in the interval from 0 to s-1. For the other edge w>=M ensures a
positive digit, so either short rule takes w to s-1-w+M at cost
one. The result is again low.

### Appending a digit in the positive reflection

Take x=(p,v). At v<l(p) the two complementary low digits sum to
l(p)-1. Direct substitution gives A(x)=A(p) and the label rule
lifts by applying the shorter positive reflection.

Otherwise use r=c(p)+v-l(p) and let u=W_r(Qp). This is the
shorter edge used to form the label. With B evaluated at r, the
two high digits are L_r(p) and L_r(u). Substitution gives

    A(x)=A(p)+A(u)-B_W(Qp).

The second and third terms sum to a nonnegative debit by the
shorter outside bound. After lifting Q on p, the low digit is
s-1-w-A(p), at least this debit by the hypothesis on w. Therefore
the lifted shorter W and then Q apply, ending at s-1-w-A(x)
as required. The mass argument of W shifts by c-1, and its
duration stays the same. This gives the prescribed label cost
and span.

### Appending a digit in the outside reflections

At v>0 either short rule gives B=A(p). Its endpoint has parent
Qp, proving both bounds. Its lift uses only the shorter Q and
the unchanged relative length L of that parent.

At v=0, the W edge uses the shorter J at p, appends zero and adds
one to the duration. Thus B_W(p,0)=B_J(p) and the shorter result
applies. At either end the reserve of the full name is at least
the reserve of its parent.

For J at zero, expand its path on the shorter names. Write its
successive J edges as

    p_i -> u_i,        p_0=p,        p_(i+1)=Q u_i,

stopping at the first u_k with c(u_k)<M. For i<k we have c(u_i)=M
and L(u_i)=l(u_i). Each reflected fixed point can be expanded by
retracing the approach path. The endpoint is (u_k,0) and the
duration is one plus all shorter J durations and the intervening
spans. Consequently

    B_J(p,0) = sum_(i=0..k) B_J(p_i) - sum_(i=0..k-1) A(u_i).

Pair each subtracted A with its preceding or following B to get
both endpoint bounds. Moreover

    A(u_k)-B_J(p,0) = sum_(i=0..k) (A(u_i)-B_J(p_i)).

The available w covers this entire sum because A(u_k,0)>=A(u_k).
Every shorter J followed by Q can therefore be lifted in turn.
On the final J omit its following Q. The costs of the intermediate
names equal the full mass until precisely the same stopping
condition is reached. The lifted edge has the stated endpoint
and unchanged duration. This completes the induction.

## Verification

Run `python -m unittest mass_kernel_lift_test`. Tests check all
present names through half mass seven, both edges for every
admissible small lift, repeated lifted motion in both orders at
the sixteen-cell kernel, and binary division with a quotient
over 1200 bits long.
