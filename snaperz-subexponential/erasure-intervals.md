# Independent layers of an activation window

There is a stationary row law at **every** parameter of the
[deletion law](erasure-law.md), including its upper endpoint.
The row can extend infinitely to the left. Growing an observation
window by one tick, at **either** end, reveals an independent
prefix. Its width distribution depends only on the current
window length. Switching the order of two such extensions
gives a local rule for a whole ordinary inverse sweep.

In particular the atom growth threshold \(1/\beta\) is the
largest z for which the following two conditions can hold on
a row Y with a right endpoint.

* The inverse sweep I preserves its law.
* For every measurable set B of rows,
  \(\Pr(Y\in B\Vert 1)=z\Pr(Y\in B)\).

If we require every site to become positive at some nonnegative
inverse time, the law is unique. It is finite almost surely if
\(E(z)<\infty\), infinite almost surely otherwise. Here E counts
all erodible rows by width. An infinite case would require
\(z>1/4\). Its existence remains open.

## Two finite factorizations

Take time to run in the direction of I. All finite rows here are
Catalan, including empty. Let \(F_h\) contain those rows with
every site occupied somewhere in times \(0,\ldots,h-1\).
Then \(F_0\) contains only empty. Write \(V_{h-1}(z)=1/\delta_h(z)\)
for its series by width, where \(\delta_h=q(0^h)\) and \(\delta_0=1\)
as in [the activation count](terminal-atom-growth.md).

Use two sets of prefixes, both specified at the **old** time zero.
Require their terminal site to stay empty throughout the h old
observations, with an empty word always allowed.

* \(C_h^+\) consists of such x with \(x\in F_{h+1}\).
* \(C_h^-\) consists of such x with \(Ax\in F_{h+1}\),
  where A is the ordinary forward sweep.

There are two bijections onto \(F_{h+1}\), each taking a layer x
and a row \(y\in F_h\).

\[
  (x,y)\longmapsto
  \begin{cases}
    x\Vert y&x\in C_h^+ \quad\text{(add time h)},\\
    A(x\Vert y)&x\in C_h^- \quad\text{(add time −1)} .
  \end{cases}                                                    \tag{1}
\]

To invert, first move to old time zero, then split immediately
after the rightmost site missed in the h old observations.
If there is none, take x empty. The suffix evolves independently
up to and including time h since the input to each separating
inverse gate has zero on its left. Coverage forces mass at least
length in every suffix prefix by the
[first-deficit test](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).
Thus the suffix is Catalan since it has mass at most its length,
and x is also Catalan. The restriction at time h now follows
by independence. At time −1 a boundary interaction is possible,
but the last gate acting on x from the right preserves that site's
positivity, so the needed coverage on x is precisely the test on
Ax. This also proves sufficiency. At \(h=0\) use the whole row as x.

Both layer series equal
\[
             \frac{\delta_h(z)}{\delta_{h+1}(z)}.
\]
At any \(0\le z\le1/\beta\) the series converge and the denominators
are positive by the [threshold theorem](erasure-law.md).
Choose a row in \(F_h\) with probabilities
\(\nu_h(y)=\delta_h z^{|y|}\). In either extension independently
choose a layer x with probabilities
\[
              \frac{\delta_{h+1}}{\delta_h} z^{|x|}.
\]
The output has law \(\nu_{h+1}\). In particular a prescribed order of
extensions, or an order chosen from the layers already exposed, uses
independent increments in width. With an adaptive order the final
row law need not be \(\nu_{h+1}\), since conditioning on the choice
of direction can bias the inner row.

## Swapping adjacent extensions

For fixed h the following two sets of ordinary concatenations are
equal, with **unique** parses on both sides.
\[
      C_{h+1}^-\Vert C_h^+ = (I C_{h+1}^+)\Vert C_h^- .          \tag{2}
\]
Given \(b\Vert a\) from the left, split \(A(b\Vert a)\) after the
rightmost miss in times 0 through h. Write the result as
\(d\Vert t\), and set \(c=I t\). Then
\[
       b\Vert a=I d\Vert c,\qquad
       A(b\Vert a\Vert y)=d\Vert A(c\Vert y)
                      \quad\text{for all }y\in F_h.             \tag{3}
\]

Indeed start with the empty inner row. Reverse the last two
extensions in (1), first removing the later observation, then
the earlier. The row at the original inner times is entirely
missed at its terminal, since b is followed by a, both silent
there. Thus the inner row is still empty. This gives the first
equality, using silence of d on the inverse input. Conversely
start with d and c, and remove in the other order. At old time
zero \(I d\Vert c\) again has a silent terminal for h ticks,
so the inner row is empty in this order as well. This gives
both uniqueness and surjectivity. For the second equality
apply I to its right side and use silence of d again.

The rule even works at \(h=0\). As one caveat, \(C_h^+\) is the
free list of [height-h blocks](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row),
but \(C_h^-\) need not be closed under concatenation. For example
\(20\in C_1^-\), while \(2020\notin C_1^-\).

## A sweep on the layers

Write the starting row of an erodible trajectory as
\(a_j\Vert\cdots\Vert a_0\), \(a_i\in C_i^+\), padding by empty
layers above j. To apply I, start a carrier \(c=I a_0\) in
\(C_0^-\). For \(h=0,1,\ldots\), take \(d=a_{h+1}\), use the
right-to-left parse in (2) to write \(I d\Vert c=b\Vert a\),
emit a as the output layer of index h and replace c by b.

After processing h, the carrier followed by all outputs in
descending order is exactly I applied to the input through
layer \(h+1\). Indeed all input boundaries above layer zero
are silent for the first inverse step. This proves the claim
inductively. The carrier is empty for all sufficiently large h
on a finite erodible row, since its image under I also has
finite activation time. Thus the output layers are exactly the
sorted factorization of the image. No bound on how high a layer
the packed trajectory may need is implied here.

## The stationary row

Use finite Catalan rows and left-infinite rows on which each finite
suffix has mass at most its length. The right end is fixed. Each
coordinate k from the right, numbered from one, is bounded by k.
Such an infinite row is a limit of finite Catalan rows on every
fixed suffix. To realize any suffix of deficit d, put an initial
pile \(1+d\) in front. The [local inverse rule](local-history.md)
extends I continuously to these rows. Finite rows are isolated,
using an end marker for their left boundary.

Sample all the later layers \(a_i\) independently, as in (1).
Prepending them in order defines Y. If the total width is finite
then the row eventually stops growing. Each finite erodible row
x has probability
\[
             \lim_{h\to\infty}\delta_h z^{|x|}
                        =z^{|x|}/E(z) .
\]
This follows from its unique factorization, with the convention
\(1/\infty=0\). Summing gives the finite versus infinite
alternative. Every site present in Y belongs to some finite
covered suffix and is eventually occupied, by silence at the
corresponding boundary. The terminal is one exactly when
\(a_0\ne\varnothing\). This layer is a geometric number of
singletons, with another singleton having probability z. This
gives the second probability identity in the statement.

To see I-invariance take \(Y_{h+1}=a_h\Vert\cdots\Vert a_0\)
and use the **earlier** inverse of (1). The suffix of
\(IY_{h+1}\) after the rightmost miss over h observations has
law \(\nu_h\). If the limiting row is infinite, the length of
this suffix tends to infinity in probability, since \(\nu_h\)
is also the law of \(Y_h\). Thus every fixed right window of
\(IY_{h+1}\) has the same limit as that of \(Y_h\). Use continuity
of I. In the finite case the result follows directly because I
permutes erodible rows of each width. Equivalently, (2) moves
independent layers past the carrier one at a time, keeping both
the masses and the product weights.

## Necessity and uniqueness

First take **any** law satisfying the two probability identities.
Record successive steps of the [reverse eroder M](reverse-erasure.md)
as bits, one when popping a terminal singleton and zero when
applying I. The empty row gives zeros forever. On finite rows
applying I acts on these records by \(T(bw)=P^b w\), where P is
singleton insertion. This follows by the erasure reflection and
the corresponding forward identity. Each finite prefix is local,
so it holds on infinite rows too. The conditional singleton
property gives probability z to an initial one and leaves the
original law after its removal. Thus the
[deletion-law theorem](erasure-law.md) gives \(z\le1/\beta\)
and fixes every record probability. In particular terminal silence
for h inverse observations, including empty, has probability
\(\delta_h\).

We will use that I has an almost sure inverse. An infinite row
with only finitely many zeros ends toward the left in all ones,
by the suffix mass inequalities. On such rows the limiting deficit
of increasingly long suffixes is a finite integer. The all-one
part persists under I and the limiting deficit increases by one,
since the inverse current through its interior is −1 to the right.
This set is forward invariant. Stationarity gives it no inflow
of positive measure, and a finite invariant measure on it would
have a distribution on nonnegative integers preserved by adding
one. Hence it is null. At an output having zeros arbitrarily far
left, the unique preimage is obtained by the ordinary sweep from
any sufficiently distant zero. Indeed a zero at the gate input
leaves the next cell unchanged, so sites to its left no longer
affect the answer. This gives a measurable inverse on a set of
full measure, also for every fixed iterate.

Let B be any measurable set of rows with terminal silence for h
inverse observations. For every \(x\in F_h\),
\[
                  \Pr(Y\in B\Vert x)=z^{|x|}\Pr(Y\in B).       \tag{4}
\]
To prove this choose the first time \(t<h\) the last site of
nonempty x is positive. Write \(I^t x=u\Vert1\), and put
\(x'=A^t u\). Then \(x'\in F_h\). For each remaining site,
consider the two intervals from time t, going backward and
forward. Its first positive time in either direction is unchanged
by removing a site farther right. In the inverse direction this
uses the idle gate at a zero. In the ordinary direction the gate
on the right always preserves positivity, so up to the first
positive output the site also isolates the prefix. This proves
coverage on the union of the two intervals.

Applying \(I^t\) to \(B\Vert x\) and to \(B\Vert x'\) yields
\(I^t B\Vert u\Vert1\) and \(I^t B\Vert u\), respectively.
The boundary is silent on all inputs. Stationarity and almost
sure invertibility make their probabilities differ by the
factor z. One may discard exceptional left rows before this
comparison, since a finite suffix cannot change whether there
are zeros arbitrarily far to the left. Induction proves (4).

Take B to be the entire silent event. The disjoint events in
(4) exhaust probability one, since
\(\delta_h V_{h-1}(z)=1\). Their x is exactly the covered suffix
after the rightmost miss. It has law \(\nu_h\) and is independent
of the remaining prefix. Under the requirement that every site
eventually activates, these suffixes converge to the whole row.
This proves uniqueness.

In fact if \(E(z)=\infty\), the same conclusion follows without
that requirement, since the suffix widths tend to infinity in
probability. If \(E(z)<\infty\), all the solutions are obtained
by putting an independent stationary prefix with permanently
silent terminal before the finite erodible row. Indeed let B in
(4) range over subsets of the permanently silent event and take
h large enough for each x. This event has probability \(1/E(z)\)
and the products with all erodible x exhaust probability one.
Its conditional law is stationary by forward invariance. The
converse follows by silence, which decouples the two parts.

## A stopping rule for the triangular counts

Let \(Z_h=\sum_{i<h}|a_i|\) be the covered suffix length. For
\(u\ge1\) stop at the first h with \(h-Z_h=u\). The difference
starts at zero and increases by at most one per tick. The exact
mass function at finite stopping times is
\[
     \Pr(\text{stop at }m+u)
           = K_{m,u}\,z^m\delta_{m+u}(z),                       \tag{5}
\]
with \(K_{m,u}\) as in the
[triangular activation theorem](terminal-atom-growth.md).
Indeed each nonempty layer i before stopping must have
\(i<Z_i+u\), precisely the deadline on its rightmost block.
All other blocks in that layer have looser deadlines. Conversely
these inequalities and \(Z_{m+u}=m\) exclude an earlier stop,
since a stop before a subsequent nonempty layer would violate
that layer's inequality. After the last such layer the difference
increases by one each step.

At interior z the stop is almost surely finite. The mean length
of \(Y_h\) is \(O(h^\theta)\) with \(\theta<1\) by the
[entropy estimate](erasure-operators.md#entropy-and-the-time-until-insertion-finishes),
which only uses its width series. Failing to stop by h requires
\(Z_h>h-u\). At the upper endpoint the same finite stopping
claim holds when E converges, since the row is then finite.
Equation (5) alone leaves open a possible infinite stopping time
in an infinite-row case at the endpoint.

Run `python3 -m unittest test_erasure_intervals` for the
[finite implementation](erasure_intervals.py). Tests check both
directions of (1) through width eight, the two extension orders
with every admissible inner row, (4)'s shortening operation, the
reverse deletion polynomials through nine observations and the
whole layer sweep on every erodible row through width eight.
