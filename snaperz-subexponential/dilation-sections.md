# Weighted dilation checkpoints: a small canonical section with an unpaid clock

The cap-five forced-suffix examples did not produce a recursive ordinary
sweep reduction. The next construction returns to the actual canonical
orbit. It gives explicit checkpoints, including the root at every width,
whose total number is exp(O(N/r)+O(log N)) for block size r. Their exact
cardinality is computable in polynomial time.

**The return clocks remain unresolved.** The supplied implementation
finds each return by literal simulation and charges every sweep. It is
not a subexponential algorithm. Small checkpoint sets alone do not make
long gaps easier; an extreme case below makes that limitation explicit.

## 1. An injective block encoding

Choose positive integer widths w=(w_0,...,w_(m-1)), with sum N. A reduced
word a belongs to the weighted Catalan domain when

    a_i >= 0;
    sum_i w_i a_i = N;
    sum_(i<j) w_i(a_i-1) >= 0 for every j.

Encode each coordinate using a block of its assigned width:

    D_w(a_i) = (0^w_i)                         if a_i=0;
             = (w_i(a_i-1)+1, 1^(w_i-1))      if a_i>0.

Concatenate the blocks. Each has mass w_i a_i. A zero block decreases
the prefix surplus throughout, so its endpoint inequality is sufficient.
A positive block first increases the surplus and then keeps it constant.
Thus the reduced inequalities are exactly the Catalan inequalities of
the expanded state. The block contents uniquely determine a_i, proving
an injection onto an explicitly recognizable section Q_w of C_N.

Encoding and recognition take O(N) coordinate work. The section does not
claim to describe intermediate physical states between its visits.

For constant width r, the reduced domain is precisely C_m. Write D_r
for this homogeneous encoding. A direct substitution gives

    D_r(D_s(a)) = D_(rs)(a).                                  (1)

The first coordinate of a positive composite block is rs(a_i-1)+1,
followed by rs-1 ones; a zero composite block stays zero. Also

    D_r(R_m) = A_(rm)^(r-1) R_(rm).                           (2)

Consequently every homogeneous section meets the canonical cycle at a
known entrance, without an orbit search. Equation (1) gives compatible
nested sections, rather than an identification of their induced maps
with the original sweep.

## 2. Small sections at every physical width

To include R_N itself and handle prime widths too, write

    N-1 = kr+s,      0 <= s < r,

and use block widths (1,r,...,r,s), omitting s when it is zero. The root
has reduced coordinates (N,0,...,0), and the all-one physical state has
all reduced coordinates one.

There are k full r-blocks. Their reduced values have total at most
floor(N/r). The number of such nonnegative k-tuples is

    binom(k+floor(N/r), k).

The head and optional remainder values each have at most N+1 choices.
Ignoring prefix conditions only increases the count, so

    |Q_w| <= (N+1)^2 binom(k+floor(N/r),k)
          = exp(O(N/r)+O(log N)).                             (3)

This is a uniform section-size bound, not a bound on p_N. At r near
sqrt(N), the canonical first-return orbit has at most exp(O(sqrt(N)))
distinct checkpoints, because it is a cycle in Q_w.

The exact size also has a simple dynamic program. After processing blocks
of total width W, retain the number of assignments at each used mass M.
For the next block of width w, try a>=0 with M+wa<=N and M+wa>=W+w.
At the end take mass N. There are at most N+1 masses and at most N+1
choices per block, hence O(m N^2) integer additions; the counts have
O(N) bits. This counts the entire section without constructing its states.

## 3. The induced map and its exact weights

For a reduced state a, let tau_w(a) be the first positive time when
A_N^t D_w(a) lies in Q_w. This exists because A_N is a finite permutation.
Define

    F_w(a) = D_w^(-1)(A_N^tau_w(a) D_w(a));
    V_w(a) = sum_(0<=t<tau_w(a)) (A_N^t D_w(a))_last.

F_w is a permutation of the reduced domain. Starting at the reduced
canonical root, its primitive lap gives exactly

    p_N = sum tau_w(a),       v_N = sum V_w(a).

The established section-parity theorem then gives epsilon_N=v_N mod 2
and T_N=(1+epsilon_N)p_N-N+1 for N>=2. The width-one exception is handled
separately. Each event retains its full endpoint, time, and terminal count.

Nested sections compose these weights exactly. For example, first take
returns of A_(rsm) to D_r(C_(sm)); then take returns of that induced map
to D_s(C_m). By (1), this is the first-return map of the original sweep
to D_(rs)(C_m). Its physical clock and observation are the sums along the
intermediate returns. This proves closure under induction of sections;
it supplies no cheap procedure to evaluate those induced maps.

The precise algorithmic target is now an endpoint/clock/count constructor
for the balanced sections, on their canonical entrances, with per-return
cost exp(O(r)) poly(N). Combining that hypothetical bound with (3) would
give exp(O(r+N/r)) poly(N) total work, and exp(O(sqrt(N))) at a balanced
choice of r. No such constructor is presently known or implemented.

## 4. Why neither the state count nor the old sweep is the answer

With weights (1,N-1), N>=2, the section contains exactly R_N and O_N.
The first clock from R_N is N-1; the return from O_N is p_N-N+1.
Thus a two-state induced map can retain essentially the whole original
counting problem in one edge. The proposed balanced construction must
earn its clock bound; sparsity alone proves none.

The homogeneous induced map is not generally a power of the lower
ordinary sweep. At reduced width four and r=2, the first section return
from D_2(2,0,2,0) takes ten sweeps and decodes to (1,1,2,0). Those two
reduced states lie on different ordinary A_4 cycles. This explicitly
rejects substituting ordinary lower powers for the new induced maps.

Likewise the earlier cap-five thirty-step head experiment did not close
on ordinary suffix cycles: with B=(1,1,3,1,0,2), the states

    B || 0 || (2,1,1,1,1,0) || 0
    B || 0 || (4,0,0,1,1,0) || 0

are thirty sweeps apart while following the prescribed six-cell head
trace. Their displayed suffixes are in different ordinary A_6 cycles.
Nearby periodic-background perturbations either escaped cap five or
failed to exhibit a proved repeating transformation. These failures
motivate using an explicit induced family, not claiming its clock solved.

## 5. Implementation scope

[dilation_sections.py](dilation_sections.py) implements the encoding,
recognizer, cardinality DP, and a budgeted literal reference counter.
It constructs no full Catalan atlas to count a canonical orbit. It does
perform exactly p_N physical sweeps, plus checkpoint recognition and
endpoint reconstruction. A sweep budget expiring is an incomplete return,
never an inferred period or a rejected mathematical state.

The next useful result must calculate a nontrivial return without paying
for its full source gap, or prove that a specified recursive clock family
cannot close. Enlarging the checkpoint census alone would not supply it.
